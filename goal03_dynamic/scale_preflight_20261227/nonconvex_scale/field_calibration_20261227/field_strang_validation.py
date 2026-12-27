"""Independent conjugate-field stationary DEVELOPMENT validation.
Paired coarse/fine symmetric passive stochastic trapezoid, tamed active half steps.
No active time-arrow targets or confirmation."""
from field_static_preflight import *
from strang_passive_kernel import StrangChain
class FieldStrang(StrangChain):
    def __init__(self,R,r,H,h):
        self.model=FieldModel(R,[(r,H)],1);self.q=self.model.q[0,0];self.N=len(self.q);self.h=h;self.r=r;self.H=H
        self.a=np.exp(-self.q*h);self.beta=-np.expm1(-self.q*h)/self.q/2;self.c=np.sqrt(-np.expm1(-2*self.q*h)/self.q)
        self.A=1/self.beta-self.q;self.L=max(0.,-r);self.alpha=self.A.min()-self.L;assert self.alpha>0
        self.it=0;self.maxres=0.
    def D(self,X):
        Y=super().D(X);Y[:,self.model.i0]+=self.H;return Y
    def initial(self,rng,n,mix=True):
        z=realnoise(rng,n,self.N)/np.sqrt(self.q);z[:,self.model.i0]+=np.where(np.arange(n)%2,1.,-1.) if mix else 0.
        return z
    def solve(self,base,tol=None):return super().solve(base,tol=max(self.h**4,1e-12) if tol is None else tol)
    def step_noise(self,X,z):return self.half(self.solve(self.mean(X)+self.c*z))
def paired(R,r,H,seed,n=12,h=.004,burn=6.,sample=12.,tag='validate'):
    t=time.time();rng=np.random.default_rng(seed);C=FieldStrang(R,r,H,h);F=FieldStrang(R,r,H,h/2);X=C.initial(rng,n);Y=X.copy();out=[[],[]];idx=np.r_[C.model.i0,np.flatnonzero(C.model.K==9)]
    B=round(burn/h);total=B+round(sample/h);stride=max(1,round(.016/h))
    for j in range(total):
        z1=realnoise(rng,n,C.N);z2=realnoise(rng,n,C.N);zc=(F.a*F.c*z1+F.c*z2)/C.c
        X=C.step_noise(X,zc);Y=F.step_noise(F.step_noise(Y,z1),z2)
        if j>=B and (j-B)%stride==0:
            for k,Z in enumerate([X,Y]):out[k].append(Z[:,idx].copy())
        if j%500==499:print('paired',R,tag,j+1,total,time.time()-t,flush=True)
    films=np.array(out);rows=[report(f[:,None],h*stride)[0]for f in films]
    # chain jackknife of coarse/fine correlated nonlinear metrics from common Brownian noise
    ds=[]
    for j in range(n):
        v=[]
        for lev in range(2):
            Z=np.delete(films[lev],j,axis=1);u=Z[...,0].real.mean();s0=np.mean((Z[...,0].real-u)**2);s1=np.mean(abs(Z[...,1:])**2);v.append([u/np.sqrt(s0),np.sqrt(max(0,s0/s1-1))/(2*np.pi)])
        ds.append(np.array(v[1])-v[0])
    ds=np.array(ds);delta=np.array([rows[1]['mean_norm']-rows[0]['mean_norm'],rows[1]['xi_over_L']-rows[0]['xi_over_L']])
    result=dict(scope='independent conjugate field development finite burn and paired step numerical validation, no continuum or true invariant certificate',R=R,r=r,H=H,physical_r=r/(R/3)**2,physical_H=H/(R/3)**2.5,n=n,seed=seed,h=[h,h/2],burn=burn,sample=sample,rows=rows,paired_delta=delta.tolist(),paired_jackknife_SE=np.sqrt((n-1)/n*np.sum((ds-ds.mean(0))**2,axis=0)).tolist(),solver_residual=[C.maxres,F.maxres],elapsed=time.time()-t)
    (here/f'R{R}_{tag}.json').write_text(json.dumps(result,indent=2)+'\n');np.savez_compressed(here/f'R{R}_{tag}_{seed}.npz',films=films);print(result,flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--R',type=int,required=True);p.add_argument('--r',type=float,required=True);p.add_argument('--H',type=float,required=True);p.add_argument('--seed',type=int,required=True);p.add_argument('--n',type=int,default=12);p.add_argument('--burn',type=float,default=6);p.add_argument('--sample',type=float,default=12);p.add_argument('--h',type=float,default=.004);p.add_argument('--tag',default='validate');a=p.parse_args();paired(a.R,a.r,a.H,a.seed,a.n,a.h,a.burn,a.sample,a.tag)
