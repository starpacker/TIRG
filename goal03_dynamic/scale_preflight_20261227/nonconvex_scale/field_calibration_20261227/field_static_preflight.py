"""Development-only independent physical conjugate source calibration.
No entropy targets, no confirmation; explicit exponential Euler is only a preflight."""
import sys,os,time,json
from pathlib import Path
here=Path(__file__).resolve().parent;sys.path.insert(0,str(here.parent))
from active_calibration import Model,realnoise,summary,modes
from scipy.fft import next_fast_len
import numpy as np
from multiprocessing import Pool
TARGET=.28
class FieldModel(Model):
    def __init__(self,R,params,n):
        self.R=R;self.keys,self.K=modes(R);self.N=len(self.K);self.idx={tuple(k):i for i,k in enumerate(self.keys)};self.i0=self.idx[(0,0,0)]
        self.P=next_fast_len(4*R+1);self.pos=np.flatnonzero(self.keys[:,2]>=0);self.neg=np.flatnonzero(self.keys[:,2]<0);self.coord=tuple((self.keys[self.pos]%self.P)[:,d]for d in range(3))
        self.kap=R/3;self.u=self.kap;self.g=.02*self.kap**-.5;self.rs=np.array([p[0]for p in params]);self.hs=np.array([p[1]for p in params]);self.n=n
        m0=9/(2*np.pi*TARGET)**2;self.m=np.full(len(params),m0);self.b=np.zeros(len(params));self.q=self.K[None,None]+self.m[:,None,None]
    def drift_defect(self,X):
        out=super().drift_defect(X);out[...,self.i0]+=self.hs[:,None];return out
    def initial(self,rng):
        z=realnoise(rng,self.n,self.N)[None]/np.sqrt(self.q);z=np.broadcast_to(z,(len(self.rs),self.n,self.N)).copy();s=np.where(np.arange(self.n)%2==0,-1.,1.);z[...,self.i0]+=s;return z
def initial(R):
    k,K=modes(R);kap=R/3;u=kap;g=.02*kap**-.5;m=9/(2*np.pi*TARGET)**2
    r=m-u*np.sum(1/(m+K))/2;h=-g*np.sum(K/(m+K));dh=.50*kap**2.5;dr=.60
    return [(r,h),(r-dr,h),(r+dr,h),(r,h-dh),(r,h+dh)]
def report(film,dt):
    # independent-chain jackknife for nonlinear moments; no stationary/continuum certificate.
    res=summary(film,dt)
    for a,r in enumerate(res):
        Z=film[:,a];J=[]
        for j in range(Z.shape[1]):
            X=np.delete(Z,j,axis=1);mu=X[...,0].real.mean();s0=np.mean((X[...,0].real-mu)**2);s1=np.mean(abs(X[...,1:])**2)
            J.append([mu,mu/np.sqrt(s0),np.sqrt(max(0,s0/s1-1))/(2*np.pi)])
        J=np.array(J);r['mean_norm']=r['mean_zero']/np.sqrt(r['S0']);r['jackknife_SE']=(np.sqrt((len(J)-1)/len(J)*np.sum((J-J.mean(0))**2,axis=0))).tolist()
        z=Z[...,0].real-r['mean_zero'];r['centered_skew']=float(np.mean(z**3)/r['S0']**1.5)
        r['chain_mean']=Z[...,0].real.mean(0).tolist()
    return res
def run(R,seed,params=None,n=6,h=.006,burn=3.,sample=5.,tag='initial'):
    params=initial(R)if params is None else params;t=time.time();rng=np.random.default_rng(seed);M=FieldModel(R,params,n);X=M.initial(rng);film=[];stride=2
    b=int(round(burn/h));total=b+int(round(sample/h));idx=np.r_[M.i0,np.flatnonzero(M.K==9)]
    for j in range(total):
        X=M.step(X,realnoise(rng,n,M.N),h);assert np.all(np.isfinite(X))and np.max(np.linalg.norm(X,axis=-1))<30
        if j>=b and (j-b)%stride==0:film.append(X[...,idx].copy())
        if j%300==299:print('field',R,tag,j+1,total,time.time()-t,flush=True)
    film=np.array(film);rows=report(film,h*stride);data=dict(scope='independent physical conjugate field development preflight, numerical finite burn/grid only',R=R,N=M.N,kappa=M.kap,seed=seed,tag=tag,params=np.array(params).tolist(),physical_params=(np.array(params)/np.array([M.kap**2,M.kap**2.5])).tolist(),n=n,h=h,burn=burn,sample=sample,rows=rows,elapsed=time.time()-t)
    (here/f'R{R}_{tag}.json').write_text(json.dumps(data,indent=2)+'\n');np.savez_compressed(here/f'R{R}_{tag}_{seed}.npz',film=film);print('completed',R,tag,[(x['mean_norm'],x['xi_over_L'])for x in rows],time.time()-t,flush=True);return R
if __name__=='__main__':
    with Pool(3)as p:list(p.starmap(run,[(3,202612270701),(4,202612270702),(5,202612270703)]))
