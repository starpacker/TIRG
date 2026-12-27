"""Lag-coupled discrete invariant static moments at frozen conjugate-field candidates.
No arrow measurements. Complete only if every pair coalesces."""
from field_strang_validation import *
def run(R,r,H,seed,n=16,h=.004,lag=.016,k_time=2.,m_time=8.,maximum=40.):
    t=time.time();C=FieldStrang(R,r,H,h);rng=np.random.default_rng(seed);i0=C.model.i0;shell=C.model.K==9;steps=round(lag/h);k=round(k_time/lag);m=round(m_time/lag)
    def obs(X):
        z=X[:,i0].real
        return np.column_stack([z,z*z,np.mean(abs(X[:,shell])**2,axis=1),z**3,z**4])
    X=C.initial(rng,n);Y=C.initial(rng,n)
    for _ in range(steps):X=C.prop(X,rng)
    tau=np.zeros(n,int);base=np.zeros((n,5));corr=np.zeros_like(base)
    for j in range(1,round(maximum/lag)+1):
        tau[(tau==0)&np.all(X==Y,axis=1)]=j
        if k<=j<=m:base+=obs(X)/(m-k+1)
        if j>k and not np.all(tau>0):corr+=min(1,(j-k)/(m-k+1))*(obs(X)-obs(Y))
        if j>=m and np.all(tau>0):break
        for _ in range(steps):
            if np.all(tau>0):X=C.prop(X,rng);Y=X.copy()
            else:X,Y,_,_=C.pair(X,Y,rng)
        if j%round(1/lag)==0:print('field lag',R,j*lag,np.count_nonzero(tau),time.time()-t,flush=True)
    complete=bool(np.all(tau>0) and j>=m);H0=base+corr
    out=dict(scope='independent field fixed-step lag-coupled invariant developer estimator, no continuum certificate',R=R,r=r,H=H,seed=seed,n=n,h=h,lag=lag,complete=complete,met=int(np.count_nonzero(tau)),tau=tau.tolist(),elapsed=time.time()-t,residual=C.maxres)
    if complete:
        def stat(A):
            m=A.mean(0);N=len(A);mu=m[0];s0=m[1]-(A[:,0].sum()**2-np.sum(A[:,0]**2))/(N*(N-1));s1=m[2];xi=np.sqrt(max(0,s0/s1-1))/(2*np.pi);return np.array([mu,mu/np.sqrt(max(s0,1e-12)),xi,s0,s1,(m[3]-3*mu*m[1]+2*mu**3)/max(s0,1e-12)**1.5])
        a=stat(H0);jj=np.array([stat(np.delete(H0,j,axis=0))for j in range(n)]);se=np.sqrt((n-1)/n*np.sum((jj-jj.mean(0))**2,axis=0))
        out.update(stats=a.tolist(),jackknife_SE=se.tolist(),static_names=['mean_z','mean_norm','xi_over_L','S0','S1','centered_skew'],base=base.mean(0).tolist(),correction=corr.mean(0).tolist())
    (here/f'R{R}_lag_{seed}.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'R{R}_lag_{seed}.npz',H0=H0,base=base,corr=corr,tau=tau);print(out,flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--R',type=int,required=True);p.add_argument('--r',type=float,required=True);p.add_argument('--H',type=float,required=True);p.add_argument('--seed',type=int,required=True);p.add_argument('--h',type=float,default=.004);p.add_argument('--n',type=int,default=16);a=p.parse_args();run(a.R,a.r,a.H,a.seed,n=a.n,h=a.h)
