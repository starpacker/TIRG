"""Exploratory cross-fit static Hodge projection of the known active force.
Same frozen static snaps only. A finite gradient projection is NOT the true current.
"""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,CAM,drift
from static_active_harmonic_graph import analyze_matrix,LAMS
from scipy.fft import fftn
from pathlib import Path
import numpy as np,json,hashlib
HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def features(M,X,cam,Y,sqfull,cube):
    p=np.array([1,0,0]);ip=M.idx[tuple(p)];k=M.keys;kap=M.kap
    part=p-k;ids=np.array([M.idx.get(tuple(q),-1) for q in part]);ok=ids>=0
    Z=np.zeros_like(X);Z[:,ok]=X[:,ids[ok]]
    radius=np.maximum(np.linalg.norm(k,axis=1),np.linalg.norm(part,axis=1))*3/kap
    vs=[];cs=[]
    a=np.zeros_like(X);a[:,ip]=1;vs.append(X[:,ip]);cs.append(a)
    ps=CAM[cam];p2=tuple(-x for x in ps[1]) if cam=="A" else ps[1];p3=tuple(-x for x in ps[2]) if cam=="A" else ps[2];i=M.idx[p2];j=M.idx[p3];n=2 if cam=="A" else 1
    a=np.zeros_like(X);a[:,i]=n*X[:,i]**(n-1)*X[:,j];a[:,j]=X[:,i]**n
    vs.append(X[:,i]**n*X[:,j]);cs.append(a)
    for lo,hi in [(0,3),(3,6),(6,9.000001)]:
        mask=ok&(radius>=lo)&(radius<hi)
        for w in [mask.astype(float),mask*(-9*np.sum(k*part,axis=1))]:
            vs.append(np.sum(X*Z*w[None],axis=1));cs.append(2*Z*w[None])
    pos=part%M.P
    vs.append(cube[:,ip]);cs.append(3*sqfull[...,pos[:,0],pos[:,1],pos[:,2]])
    return np.stack(vs,axis=1),np.stack(cs,axis=1)
def make_grad(M,X,Y,sq,cube):
    g=[];labels=[];N=M.N;kap=M.kap
    def add(name,a):labels.append(name);g.append(a)
    e0=np.zeros_like(X);e0[:,M.i0]=1;add("zero",e0)
    bands=[]
    for lo,hi in [(0,3),(3,6),(6,9.000001)]:
        mask=(np.sqrt(M.K)/kap>=lo)&(np.sqrt(M.K)/kap<hi);bands.append(mask)
        U=X*mask;Ufield=M.field(U)
        add(f"energy_{lo}",U)
        add(f"cubic_{lo}",sq*mask+2*M.modes(Y*Ufield))
        KU=U*M.K
        add(f"K_cubic_{lo}",sq*mask*M.K+2*M.modes(Y*M.field(KU)))
        add(f"quartic_composite_{lo}",2*M.modes(Y*M.field(sq*mask)))
        E=.5*np.sum(abs(U)**2,axis=1)
        add(f"zero_energy_{lo}",X[:,M.i0,None].real*U+E[:,None]*e0)
    add("quartic",cube)
    for i,mi in enumerate(bands):
        for j,mj in enumerate(bands[i:],i):
            U=X*mi;V=X*mj;Eu=.5*np.sum(abs(U)**2,axis=1);Ev=.5*np.sum(abs(V)**2,axis=1)
            add(f"energy_product_{i}{j}",Ev[:,None]*U+Eu[:,None]*V)
    # Exact invariant closure gradients as real scalar fields, both cameras.
    for cam,ps in CAM.items():
        n=[1,2,1] if cam=="A" else [-1,1,1]
        z=np.stack([X[:,M.idx[p if k>0 else tuple(-t for t in p)]] for p,k in zip(ps,n)],axis=1)
        m=abs(np.array(n));v=z**m[None,:];grad=np.zeros_like(X)
        for a,(p,k) in enumerate(zip(ps,n)):
            ip=M.idx[p if k>0 else tuple(-t for t in p)];im=M.N-1-ip
            coef=m[a]*z[:,a]**(m[a]-1)*np.prod(v[:,np.arange(3)!=a],axis=1)
            grad[:,ip]+=coef.conj()/2;grad[:,im]+=coef/2
        add(f"closure_{cam}",grad)
    return np.stack(g,axis=1),labels
def skew(K):return (K-np.swapaxes(K,-2,-1))/2
def batch(M,X):
    Y=M.field(X);sq=M.modes(Y*Y);cube=M.modes(Y**3)
    sqfull=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3
    w=-M.g*M.K*sq
    G,labels=make_grad(M,X,Y,sq,cube)
    # exact symmetry check: invariant scalar gradient orthogonal to full spatial translation orbit
    omega=1j*M.keys[:,0][None,:]*X
    err=float(np.max(abs(np.einsum('ban,bn->ba',G.conj(),omega).real)))
    # flatten snapshots and Fourier coordinates for BLAS
    flat=G.transpose(0,2,1).reshape(-1,len(labels));wflat=w.reshape(-1)
    gram=(flat.conj().T@flat).real;rhs=(flat.conj().T@wflat).real;en=float(np.vdot(wflat,wflat).real)
    cams=[]
    for cam in CAM:
        f,c=features(M,X,cam,Y,sqfull,cube)
        mass=np.einsum('bi,bj->ij',f.conj(),f).real
        H=np.einsum('bin,bjn->ij',c.conj(),c,optimize=True).real
        dw=np.einsum('bin,bn->bi',c,w)
        Aw=skew(np.einsum('bi,bj->ij',f.conj(),dw).real)
        dg=np.einsum('bjn,ban->baj',c,G,optimize=True)
        Ag=skew(np.einsum('bi,baj->aij',f.conj(),dg,optimize=True).real)
        cams.append([mass,H,Aw,Ag])
    return gram,rhs,en,cams,labels,err
def fit(G,y):
    diag=np.diag(G);keep=diag>1e-16
    scale=np.sqrt(diag[keep]);normal=G[np.ix_(keep,keep)]/scale[:,None]/scale[None,:]
    ew,V=np.linalg.eigh((normal+normal.T)/2)
    p=ew>ew.max()*1e-10
    theta=np.zeros_like(y);theta[keep]=((V[:,p]/ew[p])@(V[:,p].T@(y[keep]/scale)))/scale
    return theta,int(np.sum(p))
def run(R):
    r,h=PARAM[R];M=FieldStrang(R,r,h,H).model
    allrows=[];symerr=0;rawshas=[]
    for seed in SEEDS[R]:
        src=HERE/f"R{R}_static_drift_{seed}_snapshots.npz";rec=json.loads((HERE/f"R{R}_static_drift_{seed}_receipt.json").read_text());assert sha(src)==rec["sha256"];rawshas.append(rec["sha256"])
        raw=np.load(src)["snapshots"];levels=[]
        for level in range(2):
            chains=[]
            for c in range(N):
                gs=ys=None;es=0.;ca=None
                for j in range(0,raw.shape[1],8):
                    G,y,en,cams,labels,err=batch(M,raw[level,j:j+8,c,:]);symerr=max(symerr,err)
                    if gs is None:gs=G;ys=y;ca=cams
                    else:
                        gs+=G;ys+=y
                        for i in range(2):
                            for z in range(4):ca[i][z]+=cams[i][z]
                    es+=en
                n=raw.shape[1]
                chains.append(dict(G=gs/n,y=ys/n,e=es/n,cams=[[z/n for z in a]for a in ca]))
            levels.append(chains)
        allrows.append(levels)
    def calc(skip=None):
        stats=[];metrics=[]
        for lev in range(2):
            data=[[v for c,v in enumerate(allrows[rr][lev]) if skip!=(rr,c)] for rr in range(2)]
            cv=[];s=[]
            for rr in range(2):
                train=data[1-rr];test=data[rr];G=np.mean([x["G"] for x in train],0);y=np.mean([x["y"] for x in train],0)
                theta,rank=fit(G,y)
                Gt=np.mean([x["G"] for x in test],0);yt=np.mean([x["y"] for x in test],0);et=np.mean([x["e"] for x in test])
                res=et-2*theta@yt+theta@Gt@theta
                s.append([rank,et,res,float(np.linalg.norm(Gt@theta-yt))])
                cstats=[]
                for cam in range(2):
                    masses,HH,Aw,Ag=[np.mean([x["cams"][cam][j] for x in test],0) for j in range(4)]
                    AA=Aw-np.einsum('a,aij->ij',theta,Ag)
                    cstats.append([masses,HH,AA])
                cv.append(cstats)
            # average held-root form estimates and identify only approximate projected A.
            forms=np.mean(cv,axis=0);stats.append(s)
            metrics.append([[analyze_matrix(C,Hh,-Hh+Aa,lam) for lam in LAMS] for C,Hh,Aa in forms])
        return np.array(stats),np.array(metrics)
    raw,point=calc();jk=np.array([calc((r,c))[1] for r in range(2) for c in range(N)])
    se=np.sqrt((len(jk)-1)/len(jk)*((jk-jk.mean(0))**2).sum(0))
    out=dict(scope="exploratory finite gradient projection of w, root crossfit; NOT actual full current or certified KL, no new acquisition",
      R=R,raw_sha256=rawshas,basis=labels,max_exact_translation_invariance_gradient_residual=symerr,
      projection_stage_stats_fields=["rank","w_energy","crossfit_residual_energy","held_normal_equation_residual"],projection_stage_stats=raw.tolist(),
      lambdas_engineering=list(LAMS),axes=["level","camera","lambda","columns"],
      columns=["Qrank","raw_B_centered_normalized_norm_from_approx_form","active_C_norm","U_01","feedback_01","F_eff_01","lambda_times_projected_resolvent_skew_01","tautological_stationarity_defect_IGNORE","Schur_algebra_error","A_norm","H_norm","Gram_orthonormal_error"],
      point=point.tolist(),chain_crossfit_jackknife_SE=se.tolist())
    (HERE/f"R{R}_static_active_hodge_projection.json").write_text(json.dumps(out,indent=2)+"\n")
    print(R,"fine stats",raw[1].tolist(),"lambda10 hodge",point[1,:,2,[2,3,4,5,6]].tolist(),"SE",se[1,:,2,[2,3,4,5,6]].tolist(),"symmetry",symerr,flush=True)
if __name__=="__main__":
    for R in PARAM:run(R)

