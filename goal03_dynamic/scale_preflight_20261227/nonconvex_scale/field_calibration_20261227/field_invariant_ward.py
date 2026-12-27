"""Optional frozen-candidate, lag-coupled discrete stationary Ward moment audit.
No candidate selection, arrows, or holdout. A continuous-time Ward residual is a diagnostic of step bias.
"""
from field_static_ward import *
def run(R,r,H,seed,n=16,h=.004,lag=.016,k_time=2.,m_time=8.,maximum=40.):
    t=time.time();C=FieldStrang(R,r,H,h);rng=np.random.default_rng(seed)
    steps=round(lag/h);k=round(k_time/lag);m=round(m_time/lag);assert steps*h==lag and 0<k<m
    X=C.initial(rng,n);Y=C.initial(rng,n)
    for _ in range(steps):X=C.prop(X,rng)
    tau=np.zeros(n,int);base=np.zeros((n,len(NAMES)));corr=np.zeros_like(base)
    for j in range(1,round(maximum/lag)+1):
        tau[(tau==0)&np.all(X==Y,axis=1)]=j
        if k<=j<=m:base+=obs(C,X)/(m-k+1)
        if j>k and not np.all(tau>0):corr+=min(1,(j-k)/(m-k+1))*(obs(C,X)-obs(C,Y))
        if j>=m and np.all(tau>0):break
        for _ in range(steps):
            if np.all(tau>0):X=C.prop(X,rng);Y=X.copy()
            else:X,Y,_,_=C.pair(X,Y,rng)
        if j%round(1/lag)==0:print('Ward lag',R,j*lag,np.count_nonzero(tau),time.time()-t,flush=True)
    complete=bool(np.all(tau>0) and j>=m);A=base+corr
    out=dict(scope='static lag-coupled fixed-step invariant Ward audit; no continuous invariant certificate',R=R,r=r,H=H,seed=seed,n=n,h=h,lag=lag,complete=complete,met=int(np.count_nonzero(tau)),tau=tau.tolist(),elapsed=time.time()-t,residual=C.maxres,observable_names=NAMES)
    if complete:
       M=C.model
       def stat(A):
          a=A.mean(0);N=len(A);mu=a[0];s0=a[1]-(A[:,0].sum()**2-np.sum(A[:,0]**2))/(N*(N-1));s1=a[2]
          # Algebraic mean source: H = r E z + u E cubic/6 - g E G (stationary).
          Hward=C.r*mu+M.u*a[6]/6-M.g*a[5]
          # At centered target, variance inverse and first-shell inverse are exact static self-energies.
          return np.array([mu,mu/np.sqrt(max(s0,1e-12)),np.sqrt(max(0,s0/s1-1))/(2*np.pi),s0,s1,(a[3]-3*mu*a[1]+2*mu**3)/max(s0,1e-12)**1.5,Hward,Hward/(R/3)**2.5,1/s0-C.r,1/s1-9-C.r,*a[-3:]])
       a=stat(A);jj=np.array([stat(np.delete(A,j,axis=0))for j in range(n)]);se=np.sqrt((n-1)/n*np.sum((jj-jj.mean(0))**2,axis=0))
       out.update(stat_names=['mean_z','mean_norm','xi_over_L','S0','S1','centered_skew','Ward_H_eff','Ward_H_phys','self_energy0_centered','self_energy1','Ward_Lz','Ward_Lz2_half','Ward_Lshell2_half'],stats=a.tolist(),jackknife_SE=se.tolist(),base=base.mean(0).tolist(),correction=corr.mean(0).tolist())
    (here/f'R{R}_ward_lag_{seed}.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'R{R}_ward_lag_{seed}.npz',A=A,base=base,corr=corr,tau=tau);print(out,flush=True)
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--R',type=int,required=True);p.add_argument('--r',type=float,required=True);p.add_argument('--H',type=float,required=True);p.add_argument('--seed',type=int,required=True);p.add_argument('--h',type=float,default=.004);p.add_argument('--n',type=int,default=16);a=p.parse_args();run(a.R,a.r,a.H,a.seed,n=a.n,h=a.h)
