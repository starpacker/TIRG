"""Prospective static full-state drift diagnostic. No arrow movie or R6.
This file does not authorize acquisitions. --run-approved is only for the
operator after the owner's specific approval and frozen manifest.
"""
from field_strang_validation import FieldStrang, realnoise, np, time, json, Path
from scipy.fft import fftn
import argparse, hashlib, os
HERE=Path(__file__).resolve().parent
PARAM={3:(1.4523611275675177,-2.2997887474011196),
       4:(-.0783919686473071,-4.119815818836193),
       5:(-1.9815948315247183,-7.704731877169397)}
SEEDS={R:[202612271100+10*R+i for i in (1,2)] for R in PARAM}
H=.004; BURN=6.; SAMPLE=6.; STRIDE=.04; N=4
NOISE={9:.0007476619160650642,18:.00043839161449976796,45:.0002236587457687685}
CAM={"A":((1,0,0),(-1,-1,0),(1,2,0)),
     "B":((1,0,0),(-1,-1,0),(2,1,0))}
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def drift(M,X):
    # Untamed, continuous, engineering drift. Not numerical update drift.
    return M.drift_defect(X[None])[0]-M.q[0,0]*X
def posreps(M):
    return [tuple(p) for p,K in zip(M.keys[M.i0+1:],M.K[M.i0+1:]) if K in NOISE]
def jac_col(M,X,sq,p):
    p=np.asarray(p,int)
    k=9*np.dot(p,p); diff=M.keys-p
    mod=diff%M.P
    sqd=sq[...,mod[:,0],mod[:,1],mod[:,2]]
    # Full phi^2 exists at q-p outside the retained field modes.
    ids=np.array([M.idx.get(tuple(z),-1) for z in diff],int)
    coeff=np.zeros_like(sqd)
    ok=ids>=0;coeff[...,ok]=X[...,ids[ok]]
    out=-(M.u/2)*sqd-18*M.g*coeff*(diff@p)
    out[...,M.idx[tuple(p)]]-=(k+float(M.rs[0]))
    return out
def real_jac_and_b(M,X,p,sq,b):
    p=tuple(p); neg=tuple(-a for a in p)
    Jp=jac_col(M,X,sq,p); Jm=jac_col(M,X,sq,neg)
    Jc=(Jp+Jm)/np.sqrt(2); Js=1j*(Jp-Jm)/np.sqrt(2)
    # real field directions have Fourier coefficients (1,1)/sqrt2 and (i,-i)/sqrt2.
    v=b[...,M.idx[p]]
    B=np.stack([2*v.real**2,2*v.imag**2],axis=-1)
    G=np.stack([np.sum(abs(Jc)**2,axis=-1),np.sum(abs(Js)**2,axis=-1)],axis=-1)
    Jdiag=np.stack([np.sqrt(2)*Jc[...,M.idx[p]].real,np.sqrt(2)*Js[...,M.idx[p]].imag],axis=-1)
    return B,G,Jdiag
def measures(M,X):
    b=drift(M,X); F=M.field(X); sq=fftn(F*F,axes=(-3,-2,-1))/M.P**3
    rows=[];labels=[];m2=np.sum(abs(X)**2,axis=-1)
    for p in posreps(M):
        K=int(9*np.dot(p,p));B,G,J=real_jac_and_b(M,X,p,sq,b)
        S=-(K+M.rs[0]+M.u*m2/2)
        for j,part in enumerate(("cos","sin")):
            labels.append((p,part,K))
            rows.append(np.stack([B[...,j],G[...,j],S,J[...,j]],axis=-1))
    return np.stack(rows,axis=-2),labels,m2
def check():
    # Deterministic arbitrary polynomial field and perturbations, no integration,
    # stationary simulation, data draw, or camera/arrow acquisition.
    errors=[]; jerrors=[]
    for R in PARAM:
        r,H0=PARAM[R];C=FieldStrang(R,r,H0,H);M=C.model
        j=np.arange(M.N); k=j-M.i0
        X=(.02*np.cos(j-M.i0)+.01j*np.sin(k))[None]
        b=drift(M,X);F=M.field(X);sq=fftn(F*F,axes=(-3,-2,-1))/M.P**3
        for p in posreps(M):
            neg=tuple(-z for z in p)
            for sine in [False,True]:
                direction=np.zeros_like(X)
                direction[...,M.idx[p]]=(1j if sine else 1.)/np.sqrt(2)
                direction[...,M.idx[neg]]=direction[...,M.idx[p]].conj()
                Jp=jac_col(M,X,sq,p);Jm=jac_col(M,X,sq,neg)
                analytic=(1j*(Jp-Jm) if sine else Jp+Jm)/np.sqrt(2)
                eps=1e-6
                fd=(drift(M,X+eps*direction)-drift(M,X-eps*direction))/(2*eps)
                errors.append(float(np.max(abs(analytic-fd))))
            B,G,J=real_jac_and_b(M,X,p,sq,b)
            jerrors.append(float(abs(J.mean()-(-9*np.dot(p,p)-r-M.u*np.sum(abs(X)**2)/2))))
    assert max(errors)<2e-7, max(errors)
    # active diagonal traces of each sine/cos pair cancel, quartic trace exactly M2.
    assert max(jerrors)<1e-10, max(jerrors)
    print(json.dumps(dict(scope="deterministic algebraic FD only, physical calls zero",
         checks=len(errors),max_J_FD_abs=max(errors),max_pair_trace_error=max(jerrors))))
def simulate(R,root_index):
    r,H0=PARAM[R];seed=SEEDS[R][root_index]
    output=HERE/f"R{R}_static_drift_{seed}_snapshots.npz"
    meta=HERE/f"R{R}_static_drift_{seed}_receipt.json"
    started=HERE/f"R{R}_static_drift_{seed}_started.json"
    partial=HERE/f"R{R}_static_drift_{seed}_partial.npz"
    if output.exists() or meta.exists() or started.exists() or partial.exists():raise RuntimeError("Refusing repeat purchase; archive/inspect existing root.")
    started.write_text(json.dumps(dict(R=R,seed=seed,fixed_budget_chain_steps=3*round((BURN+SAMPLE)/H)*N,status="started; no automatic repeat"),indent=2)+"\n")
    rng=np.random.default_rng(seed);C=FieldStrang(R,r,H0,H);F=FieldStrang(R,r,H0,H/2)
    X=C.initial(rng,N);Y=X.copy();snap=[[],[]];start=time.time()
    B=round(BURN/H);total=B+round(SAMPLE/H);stride=round(STRIDE/H)
    for j in range(total):
        z1=realnoise(rng,N,C.N);z2=realnoise(rng,N,C.N)
        zc=(F.a*F.c*z1+F.c*z2)/C.c
        X=C.step_noise(X,zc);Y=F.step_noise(F.step_noise(Y,z1),z2)
        assert np.all(np.isfinite(X)) and np.all(np.isfinite(Y))
        if j>=B and (j-B)%stride==0:
            snap[0].append(X.copy());snap[1].append(Y.copy())
        if j%500==499:
            # Keep a durable partial receipt; do not analyze or repeat incomplete roots.
            tmp=partial.with_suffix(".tmp.npz"); np.savez_compressed(tmp,last_step=j+1,X=X,Y=Y,snapshots=np.array(snap));os.replace(tmp,partial)
            print("static",R,seed,j+1,total,time.time()-start,flush=True)
    snap=np.array(snap)
    # Paired snapshot permutation within each chain; do not retain movie order.
    rr=np.random.default_rng(seed+5000000)
    for c in range(N):
        snap[:,:,c,:]=snap[:,rr.permutation(snap.shape[1]),c,:].copy()
    tmp=output.with_suffix(".tmp.npz");np.savez_compressed(tmp,snapshots=snap);os.replace(tmp,output)
    data=dict(scope="static finite-step burn diagnostic only; no arrow",R=R,r=r,H=H0,seed=seed,
       coarse=H,fine=H/2,burn=BURN,sample=SAMPLE,stride=STRIDE,n=N,
       snapshot_shape=list(snap.shape),maxres=[C.maxres,F.maxres],step_count=[total,2*total],
       acquisition_calls=3*total*N,sha256=sha(output),elapsed=time.time()-start)
    meta.write_text(json.dumps(data,indent=2)+"\n");partial.unlink(missing_ok=True);print(json.dumps(data),flush=True)
def analyze(R):
    r,H0=PARAM[R];C=FieldStrang(R,r,H0,H);M=C.model
    allm=[];allm2=[];shas=[]
    for seed in SEEDS[R]:
        src=HERE/f"R{R}_static_drift_{seed}_snapshots.npz"
        receipt=json.loads((HERE/f"R{R}_static_drift_{seed}_receipt.json").read_text())
        assert receipt["sha256"]==sha(src)
        a=np.load(src)["snapshots"];assert a.shape==(2,round(SAMPLE/STRIDE),N,M.N)
        arr=[];m2=[]
        for level in range(2):
            chain=[];c2=[]
            for c in range(N):
                batches=[];v2=[]
                for i in range(0,a.shape[1],8):
                    v,lab,q=measures(M,a[level,i:i+8,c,:]);batches.append(v);v2.append(q)
                chain.append(np.concatenate(batches).mean(0));c2.append(np.concatenate(v2).mean())
            arr.append(chain);m2.append(c2)
        allm.append(np.array(arr));allm2.append(np.array(m2));shas.append(sha(src))
    data=np.concatenate(allm,axis=1);m2=np.concatenate(allm2,axis=1);kap=R/3
    # diagnostics from independent chain means: raw linear statistics, nonlinear
    # bound plug-in and paired coarse/fine difference, not an invariant CI.
    groups={}
    for i,(p,part,K) in enumerate(lab):
        groups[f"{p}_{part}"]=[i]
    for K in NOISE:
        groups[f"shell_{K}"]=[i for i,(p,part,k) in enumerate(lab) if k==K]
    for name,ps in CAM.items():
        for i,p in enumerate(ps):
            q=p if p in posreps(M) else tuple(-v for v in p)
            groups[f"camera_{name}_{i}"]=[j for j,(s,part,K) in enumerate(lab) if s==q]
    def stats(m,idx):
        a=m[:,:,idx,:].mean((1,2)); B,G,S,J=a.T
        # use individual direction then average sqrtG (Jensen upper can also
        # pool G first; it is more conservative). All in engineering units.
        K=lab[idx[0]][2];sigma=NOISE[K]
        return np.stack([B,G,S,J,B/kap**2,(-2*S-B)/kap**4/sigma,
                     (B+1.5*S+.5*np.sqrt(G))/kap**2,
                     (B+1.5*S+.5*np.sqrt(G))/kap**4/sigma],axis=-1)
    out={}
    for name,idx in groups.items():
        point=stats(data,idx);jack=np.array([stats(np.delete(data,c,axis=1),idx) for c in range(data.shape[1])])
        se=np.sqrt((len(jack)-1)/len(jack)*np.sum((jack-jack.mean(0))**2,axis=0))
        jd=jack[:,1]-jack[:,0];dse=np.sqrt((len(jd)-1)/len(jd)*np.sum((jd-jd.mean(0))**2,axis=0))
        out[name]=dict(coarse_fine=point.tolist(),chain_jackknife_SE=se.tolist(),
                paired_delta=(point[1]-point[0]).tolist(),paired_delta_SE=dse.tolist())
    payload=dict(scope="finite-step finite burn nominal only, no Gate D",R=R,sha256_raw=shas,columns=[
       "B_eff","G_eff","S_eff","S_empirical_diagonal","b_phys2_over_D","white_Cpp0",
       "v_phys2_over_D_upper_plugin","white_current2_upper_plugin"],physical_M2=(m2.mean(1)/kap).tolist(),
       chain_count=data.shape[1],groups=out)
    (HERE/f"R{R}_static_drift_analysis.json").write_text(json.dumps(payload,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--check",action="store_true");p.add_argument("--R",type=int,choices=PARAM)
    p.add_argument("--root-index",type=int,choices=(0,1));p.add_argument("--run-approved",action="store_true")
    p.add_argument("--analyze",action="store_true");a=p.parse_args()
    if a.check:check()
    elif a.analyze and a.R:analyze(a.R)
    elif a.run_approved and a.R and a.root_index is not None:simulate(a.R,a.root_index)
    else:p.error("no acquisition without explicit --run-approved; this flag is not authorization")
