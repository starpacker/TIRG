"""Exploratory same-static snapshots finite Galerkin form diagnostics.
No new paths or arrow. No finite basis result is a full operator upper bound.
"""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,CAM,drift
from scipy.fft import fftn
from pathlib import Path
import numpy as np,json,hashlib
HERE=Path(__file__).resolve().parent
LAMS=(1.,3.,10.,30.,100.)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def invsqrt(A):
    w,V=np.linalg.eigh((A+A.T)/2)
    assert w.min()>0
    return (V/np.sqrt(w))@V.T
def features(M,X,cam):
    b=drift(M,X); p=np.array([1,0,0]); ip=M.idx[tuple(p)];k=M.keys;kap=M.kap
    partner=p-k
    ids=np.array([M.idx.get(tuple(q),-1) for q in partner]);ok=ids>=0
    Z=np.zeros_like(X);Z[:,ok]=X[:,ids[ok]]
    radial=np.maximum(np.linalg.norm(k,axis=1),np.linalg.norm(partner,axis=1))*3/kap
    v=[];c=[];lap=[];labels=[]
    def add(name,vv,cc,ll=None):
        labels.append(name);v.append(vv);c.append(cc);lap.append(np.zeros(len(X),complex) if ll is None else ll)
    unit=np.zeros_like(X);unit[:,ip]=1;add("camera_x1",X[:,ip],unit)
    ps=CAM[cam]
    a=tuple(-x for x in ps[1]) if cam=="A" else ps[1]
    d=tuple(-x for x in ps[2]) if cam=="A" else ps[2]
    ia=M.idx[a];ib=M.idx[d];assert tuple((2 if cam=="A" else 1)*np.array(a)+np.array(d))==tuple(p)
    power=2 if cam=="A" else 1
    c0=np.zeros_like(X);c0[:,ia]=power*X[:,ia]**(power-1)*X[:,ib];c0[:,ib]=X[:,ia]**power
    add("camera_closure_partner",X[:,ia]**power*X[:,ib],c0)
    for lo,hi in [(0,3),(3,6),(6,9.000001)]:
        mask=ok&(radial>=lo)&(radial<hi)
        active=-9*np.sum(k*partner,axis=1)
        for stem,w in [("square",mask.astype(float)),("gradient_square",mask*active)]:
            add(f"{stem}_{lo}_{hi}",np.sum(X*Z*w[None,:],axis=1),2*Z*w[None,:])
    Y=M.field(X);sq=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3
    pos=partner%M.P
    c3=3*sq[...,pos[:,0],pos[:,1],pos[:,2]]
    add("cubic",M.modes(Y**3)[:,ip],c3,6*M.N*X[:,ip])
    f=np.stack(v,axis=1);df=np.stack(c,axis=1);lap=np.stack(lap,axis=1)
    lf=np.einsum('bfn,bn->bf',df,b)+lap
    # Complex charge p basis. Reflection implies exact real forms after orbit average;
    # Hermitian covariance and energy, antisymmetric A retained at finite sample.
    C=np.einsum('bi,bj->bij',f.conj(),f).real
    E=np.einsum('bin,bjn->bij',df.conj(),df,optimize=True).real
    L=np.einsum('bi,bj->bij',f.conj(),lf).real
    return np.stack([C,E,L],axis=1),labels
def analyze_matrix(C,H,L,lam):
    C=(C+C.T)/2;H=(H+H.T)/2
    # whiten observed two-dimensional algebra first, then orthogonalize hidden candidates.
    X=invsqrt(C[:2,:2]);P=np.zeros((len(C),2));P[:2]=X
    Z=np.eye(len(C))[:,2:];Z-=P@(P.T@C@Z)
    Cz=(Z.T@C@Z);Cz=(Cz+Cz.T)/2
    ew,V=np.linalg.eigh(Cz);keep=ew>max(1e-14,1e-10*ew.max())
    Q=Z@(V[:,keep]/np.sqrt(ew[keep]))
    T=np.concatenate([P,Q],axis=1);h=T.T@H@T;l=T.T@L@T;a=(l-l.T)/2
    defect=l+l.T+2*h
    G=lam*np.eye(len(h))+h;Gp=G[:2,:2];Gq=G[2:,2:];Hpq=G[:2,2:]
    Y0=-np.linalg.solve(Gq,Hpq.T);L0=np.vstack([np.eye(2),Y0]);S0=Gp+Hpq@Y0
    Gqi=invsqrt(Gq);S0i=invsqrt(S0)
    U=S0i@L0.T@a@L0@S0i;Cact=Gqi@a[2:,:]@L0@S0i;K=Gqi@a[2:,2:]@Gqi
    Tq=np.linalg.inv(np.eye(len(Gq))-K)
    M=Cact.T@Tq@Cact;Splus=np.eye(2)-U+M
    F=U-Cact.T@Tq@K@Tq.T@Cact
    Rp=S0i@np.linalg.inv(Splus)@S0i
    direct=np.linalg.inv(G-a)[:2,:2];err=np.max(abs(Rp-direct))
    B=(-h+a)[2:,:2];CB=Gqi@B@invsqrt(Gp)
    # Not a bound on full operator. Report signs in fixed two-feature ordering.
    return np.array([len(Gq),np.linalg.norm(CB,2),np.linalg.norm(Cact,2),U[0,1],(U-F)[0,1],F[0,1],lam*(Rp-Rp.T)[0,1],
        np.linalg.norm(defect,2),err,np.linalg.norm(a,2),np.linalg.norm(h,2),np.linalg.norm(T.T@C@T-np.eye(len(h)),2)])
def run(R):
    r,H0=PARAM[R];M=FieldStrang(R,r,H0,H).model
    roots=[];shas=[];labs={}
    for seed in SEEDS[R]:
        p=HERE/f"R{R}_static_drift_{seed}_snapshots.npz";rec=json.loads((HERE/f"R{R}_static_drift_{seed}_receipt.json").read_text())
        assert sha(p)==rec["sha256"];shas.append(rec["sha256"]);a=np.load(p)["snapshots"];lev=[]
        for level in range(2):
            chain=[]
            for c in range(N):
                cams=[]
                for cam in CAM:
                    parts=[]
                    for j in range(0,a.shape[1],8):
                        z,lab=features(M,a[level,j:j+8,c,:],cam);parts.append(z);labs[cam]=lab
                    cams.append(np.concatenate(parts,axis=0).mean(0))
                chain.append(cams)
            lev.append(chain)
        roots.append(lev)
    x=np.concatenate(roots,axis=1) # level, independent chain, cam, C/H/L, f, f
    def calc(x):
        m=x.mean(1)
        return np.array([[ [analyze_matrix(*m[l,c],la) for la in LAMS] for c in range(2)] for l in range(2)])
    point=calc(x);jk=np.array([calc(np.delete(x,c,axis=1)) for c in range(x.shape[1])])
    se=np.sqrt((len(jk)-1)/len(jk)*((jk-jk.mean(0))**2).sum(0))
    out=dict(scope="exploratory finite Galerkin on identical static full-state snapshots, reflection-projected forms; neither full operator nor time-arrow KL bound",R=R,raw_sha256=shas,labels=labs,lambdas_engineering=list(LAMS),
        feature_space="fixed charge +q1, P single coordinate plus actual closure partner, Q quadratic/gradient-square bands and cubic; exact derivative and generator of these test functions",
        axis=["level","A/B","engineering lambda","columns"],columns=["Qrank","raw_B_centered_normalized_norm","active_C_norm","U_01","feedback_01","F_eff_01","lambda_times_projected_resolvent_skew_01","stationarity_form_defect_norm","Schur_algebra_error","A_norm","H_norm","Gram_orthonormal_error"],point=point.tolist(),chain_jackknife_SE=se.tolist(),raw_chain_matrices=x.tolist())
    (HERE/f"R{R}_static_active_harmonic_graph.json").write_text(json.dumps(out,indent=2)+"\n")
    i=LAMS.index(10.)
    print(R,"fine lambda10",point[1,:,i,:].tolist(),"SE",se[1,:,i,:].tolist(),flush=True)
if __name__=="__main__":
    for R in PARAM:run(R)

