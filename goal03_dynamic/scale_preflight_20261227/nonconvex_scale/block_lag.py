"""Physical-time block lag for unbiased fixed-h invariant estimation; reduces 1/h correction length."""
from nonconvex_coupling import *
def runblock(seed,n=16,r=-1.25,h=.008,lag=.4,k=2,m=5,max_blocks=20):
    C=Chain(r,h);rng=np.random.default_rng(seed);start=time.time();steps=round(lag/h)
    X0=C.initial(rng,n);Y=C.initial(rng,n);X=X0.copy()
    for _ in range(steps):X=C.prop(X,rng)
    tau=np.zeros(n,int);base=np.zeros_like(C.f(X0));corr=base.copy()
    for j in range(1,max_blocks+1):
        eq=np.all(X==Y,axis=1);tau[(tau==0)&eq]=j
        if k<=j<=m:base+=C.f(X)/(m-k+1)
        if j>k:corr+=min(1,(j-k)/(m-k+1))*(C.f(X)-C.f(Y))
        print(seed,j,int(np.count_nonzero(tau)),time.time()-start,flush=True)
        if j>=m and np.all(tau>0):break
        for _ in range(steps):
            if np.all(X==Y):
                X=C.prop(X,rng);Y=X.copy()
            else:X,Y,met,dist=C.pair(X,Y,rng)
    done=np.all(tau>0) and j>=m
    out=dict(scope='block-lag unbiased invariant static moments of fixed implicit numerical chain; no continuum',seed=seed,n=n,r=r,h=h,lag=lag,k=k,m=m,completed=bool(done),tau_blocks=tau.tolist(),elapsed=time.time()-start)
    if done:
        H=base+corr;mu=H.mean(0);m2=((H[:,0].sum())**2-(H[:,0]**2).sum())/(n*(n-1));s0=mu[1]-m2
        out.update(mean=mu.tolist(),SE=(H.std(0,ddof=1)/np.sqrt(n)).tolist(),base_mean=base.mean(0).tolist(),correction_mean=corr.mean(0).tolist(),S0=float(s0),ratio=float(s0/mu[2]),xi_over_L_diagnostic=float(np.sqrt(max(0,s0/mu[2]-1))/(2*np.pi)))
        np.savez_compressed(here/f'block_lag_{seed}.npz',H=H,base=base,corr=corr,tau=tau)
    print(json.dumps(out),flush=True);(here/'block_lag.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':runblock(202612270571,n=12)
