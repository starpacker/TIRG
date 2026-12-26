"""Actual-field state-dependent exact-form Schur lower bound on symmetric drift curvature.
Floating numerical development; not a uniform contraction or stationary certificate."""
from nonconvex_coupling import *
from scipy.optimize import brentq
def schur(C,X):
    M=C.model;r=C.r;non=M.K>0
    Z,KZ=M.field(np.stack([X,X*M.K]));w=M.u/2*Z**2-M.g*KZ
    W=M.modes(w);aa=r+W[:,M.i0].real;bb=M.K[non][None]+r+w.min(axis=(-3,-2,-1))[:,None];z=abs(W[:,non])**2
    rr=[]
    for A,B,V in zip(aa,bb,z):
        hi=min(A,B.min())-1e-9
        def f(t):return A-t-np.sum(V/(B-t))
        if f(hi)>0:root=hi
        else:
            lo=hi-1.
            while f(lo)<0:lo=hi-2*(hi-lo)
            root=brentq(f,lo,hi)
        # global exact lower from earlier pointwise proof: -a, with curvature .028 K; the max is valid.
        rr.append(max(root,r))
    return np.array(rr),aa,bb.min(1),w.min(axis=(-3,-2,-1))
def run(seed=202612270585,n=16,h=.008,kt=1.2,mt=4.0):
    C=Chain(h=h);rng=np.random.default_rng(seed);start=time.time();X=C.initial(rng,n);rows=[]
    for j in range(round(mt/h)):
        X=C.prop(X,rng)
        if j>=round(kt/h) and (j-round(kt/h))%5==0:
            rows.append(np.stack(schur(C,X),axis=-1))
        if (j+1)%round(1/h)==0:print(seed,(j+1)*h,time.time()-start,flush=True)
    A=np.array(rows);np.savez_compressed(here/f'local_curvature_{seed}.npz',rows=A)
    out=dict(scope='state-dependent Schur curvature bound evaluated in finite-burn repaired kernel, diagnostic only; no stationarity concentration or Feynman-Kac bound',seed=seed,h=h,n=n,mean=A.mean(axis=(0,1)).tolist(),quantiles=np.quantile(A.reshape(-1,4),[0,.01,.05,.25,.5,.75,.95,.99,1],axis=0).tolist(),positive_fraction=float(np.mean(A[...,0]>0)),per_chain_mean=A[...,0].mean(0).tolist(),elapsed=time.time()-start)
    (here/'local_contraction_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
if __name__=='__main__':run()
