"""Time-averaged lag-one unbiased stationary moments for fixed implicit R4 kernel."""
from nonconvex_coupling import *
def runavg(seed,n=16,r=-1.25,h=.008,kt=1.2,mt=3.2):
    C=Chain(r,h);rng=np.random.default_rng(seed);start=time.time();k=round(kt/h);m=round(mt/h)
    X0=C.initial(rng,n);Y=C.initial(rng,n);X=C.prop(X0,rng);tau=np.zeros(n,int)
    H=np.zeros_like(C.f(X0));base=H.copy();corr=H.copy();maxj=round((mt+8)/h)
    for j in range(1,maxj+1):
        eq=np.all(X==Y,axis=1);new=(tau==0)&eq;tau[new]=j
        if k<=j<=m:base+=C.f(X)/(m-k+1)
        if j>k:corr+=min(1,(j-k)/(m-k+1))*(C.f(X)-C.f(Y))
        if j>=m and np.all(tau>0):break
        if np.all(tau>0):
            X=C.prop(X,rng);Y=X.copy()
        else:X,Y,meet,dist=C.pair(X,Y,rng)
        if j%round(.5/h)==0:print(seed,j*h,int(np.count_nonzero(tau)),time.time()-start,flush=True)
    done=np.all(tau>0) and j>=m
    out=dict(scope='time-averaged lag-one unbiased invariant moments of approximate implicit physical kernel, fixed h, no continuum or confidence certificate',seed=seed,n=n,r=r,h=h,k_time=kt,m_time=mt,completed=bool(done),tau_steps=tau.tolist(),elapsed=time.time()-start)
    if done:
        H=base+corr;mu=H.mean(0);SE=H.std(0,ddof=1)/np.sqrt(n)
        # exact unbiased connected variance via independent product U-statistic.
        m2=((H[:,0].sum())**2-(H[:,0]**2).sum())/(n*(n-1));s0=mu[1]-m2
        out.update(mean=mu.tolist(),SE=SE.tolist(),base_mean=base.mean(0).tolist(),correction_mean=corr.mean(0).tolist(),connected_S0=float(s0),ratio=float(s0/mu[2]),xi_over_L_diagnostic=float(np.sqrt(max(0,s0/mu[2]-1))/(2*np.pi)))
        np.savez_compressed(here/f'invariant_average_{seed}.npz',H=H,base=base,corr=corr,tau=tau)
    print(json.dumps(out),flush=True);(here/'invariant_average.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':runavg(202612270570)
