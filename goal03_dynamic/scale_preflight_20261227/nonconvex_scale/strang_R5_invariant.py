"""Arbitrary finite cutoff: linearly exact passive-implicit, active-explicit Gaussian preimage.
Original physical external field zero. Robust first-order stationary kernel."""
from nonconvex_coupling import *
from strang_passive_kernel import StrangChain
def run(seed=202612270600,R=5,r=-1.,h=.004,n=16,lag=.016,kt=1.6,mt=4.):
    C=StrangChain(R,r,h);rng=np.random.default_rng(seed);start=time.time();k=round(kt/lag);m=round(mt/lag);steps=round(lag/h);shell=C.model.K==9;i0=C.model.i0;b=C.model.b[0]
    def obs(X):
        z=X[:,i0].real-b;return np.column_stack([z,z*z,np.mean(abs(X[:,shell])**2,axis=1)])
    X0=C.initial(rng,n);Y=C.initial(rng,n);X=X0.copy()
    for _ in range(steps):X=C.prop(X,rng)
    tau=np.zeros(n,int);base=np.zeros((n,3));corr=base.copy()
    for j in range(1,round((mt+10)/lag)+1):
        tau[(tau==0)&np.all(X==Y,axis=1)]=j
        if k<=j<=m:base+=obs(X)/(m-k+1)
        if j>k and not np.all(tau>0):corr+=min(1,(j-k)/(m-k+1))*(obs(X)-obs(Y))
        if j>=m and np.all(tau>0):break
        for _ in range(steps):
            if np.all(tau>0):X=C.prop(X,rng);Y=X.copy()
            else:X,Y,_,_=C.pair(X,Y,rng)
        if j%round(1/lag)==0:print(seed,j*lag,np.count_nonzero(tau),time.time()-start,flush=True)
    assert np.all(tau>0) and j>=m
    H=base+corr;mu=H.mean(0);S0=mu[1]-((H[:,0].sum())**2-(H[:,0]**2).sum())/(n*(n-1));ratio=S0/mu[2]
    infl=H[:,1]-2*mu[0]*H[:,0];rs=(infl-ratio*H[:,2])/mu[2]
    out=dict(scope='second-order symmetric tamed-active passive-trapezoid fixed numerical invariant lag estimator; no physical continuum certificate',seed=seed,R=R,r=r,h=h,n=n,tau=tau.tolist(),mean=mu.tolist(),SE=(H.std(0,ddof=1)/np.sqrt(n)).tolist(),S0=float(S0),S1=float(mu[2]),ratio=float(ratio),ratio_SE=float(rs.std(ddof=1)/np.sqrt(n)),xi_over_L=float(np.sqrt(max(0,ratio-1))/(2*np.pi)),base_mean=base.mean(0).tolist(),correction_mean=corr.mean(0).tolist(),elapsed=time.time()-start)
    (here/'strang_R5_invariant.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'strang_R5_{seed}.npz',H=H,base=base,corr=corr,tau=tau)
    print(json.dumps(out),flush=True)
if __name__=='__main__':run()
