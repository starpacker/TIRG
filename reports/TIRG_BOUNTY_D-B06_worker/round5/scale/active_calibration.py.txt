"""Development-only original active Model A field at declared fixed-UV geometry.
Finite-burn exponential Euler; not an independently certified active stationary calculation.
"""
import os,sys,time,json
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.fft import rfftn,irfftn,next_fast_len
from scipy.optimize import root,brentq
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'matched_scale_dev'))
from passive_scale import modes,realnoise
class Model:
    def __init__(self,R,rs,n):
        self.R=R;self.keys,self.K=modes(R);self.N=len(self.K);self.idx={tuple(k):i for i,k in enumerate(self.keys)};self.i0=self.idx[(0,0,0)]
        self.P=next_fast_len(4*R+1);self.pos=np.flatnonzero(self.keys[:,2]>=0);self.neg=np.flatnonzero(self.keys[:,2]<0);self.coord=tuple((self.keys[self.pos]%self.P)[:,d]for d in range(3))
        self.kap=R/3;self.u=self.kap;self.g=.02*self.kap**-.5;self.rs=np.asarray(rs);self.n=n
        ms=[];bs=[]
        for r in rs:
            def f(z):
                m=np.exp(z[0]);b=z[1];v=np.sum(1/(m+self.K))
                return [m-r-self.u*(b*b+v)/2,r*b+self.u*(b**3+3*b*v)/6-self.g*np.sum(self.K/(m+self.K))]
            def b_at(m):
                v=np.sum(1/(m+self.K));src=self.g*np.sum(self.K/(m+self.K))
                return brentq(lambda b:r*b+self.u*(b**3+3*b*v)/6-src,0.,40.)
            m=brentq(lambda m:m-r-self.u*(b_at(m)**2+np.sum(1/(m+self.K)))/2,.001,100.)
            ms.append(m);bs.append(b_at(m))
        self.m=np.array(ms);self.b=np.array(bs)
        self.q=self.K[None,None]+self.m[:,None,None]
    def field(self,Y):
        a=np.zeros((*Y.shape[:-1],self.P,self.P,self.P//2+1),complex);a[...,self.coord[0],self.coord[1],self.coord[2]]=Y[...,self.pos]
        return irfftn(a,s=(self.P,)*3,axes=(-3,-2,-1))*self.P**3
    def modes(self,X):
        a=rfftn(X,axes=(-3,-2,-1))/self.P**3
        Y=np.empty((*X.shape[:-3],self.N),complex);Y[...,self.pos]=a[...,self.coord[0],self.coord[1],self.coord[2]];Y[...,self.neg]=Y[...,self.N-1-self.neg].conj()
        return Y
    def drift_defect(self,X):
        Y,KY=self.field(np.stack([X,X*self.K]))
        sq,ab,cube=self.modes(np.stack([Y*Y,Y*KY,Y**3]))
        return (self.m-self.rs)[:,None,None]*X+self.g*(ab-.5*self.K*sq)-self.u*cube/6
    def step(self,X,z,h):
        a=np.exp(-self.q*h);beta=-np.expm1(-self.q*h)/self.q;c=np.sqrt(-np.expm1(-2*self.q*h)/self.q)
        return a*X+beta*self.drift_defect(X)+c*z[None]
    def initial(self,rng):
        Z=realnoise(rng,self.n,self.N);X=Z[None]/np.sqrt(self.q);X[:, :,self.i0]+=self.b[:,None]
        return X

def summary(A,dt):
    # shape time, arm, replicate, mode (zero + first shell; complex)
    T,P,B,m=A.shape;rows=[]
    for ix in range(P):
        X=A[:,ix]
        mean=np.mean(X[...,0].real);S0=np.mean((X[...,0].real-mean)**2);S1=np.mean(abs(X[...,1:])**2)
        # split time in three equal segments, chain-level statistics (diagnostic).
        r=[]
        for j in range(B):
            for xx in np.array_split(X[:,j],3):
                m0=np.mean(xx[:,0].real);s0=np.mean((xx[:,0].real-m0)**2);s1=np.mean(abs(xx[:,1:])**2);r.append([m0,s0,s1])
        r=np.array(r)
        # stationary first-shell normalized autocovariance averaged across chains and six modes
        maxlag=min(T//4,round(.6/dt));acf=[]
        for d in range(maxlag+1):
            v=X[...,1:] if d==0 else X[d:,...,1:];u=X[...,1:] if d==0 else X[:-d,...,1:]
            acf.append(float(np.mean((v*u.conj()).real)/S1))
        acf=np.array(acf);ixcross=np.flatnonzero(acf<np.exp(-1))
        tau=None
        if len(ixcross):
            j=ixcross[0];tau=float(dt*(j-1+(acf[j-1]-np.exp(-1))/(acf[j-1]-acf[j])))
        A0=X[...,0].real-mean;acf0=[]
        for d in range(maxlag+1):
            acf0.append(float(np.mean(A0[d:]*A0[:T-d])/S0))
        ix0=np.flatnonzero(np.array(acf0)<np.exp(-1));tau0=None
        if len(ix0):
            j=ix0[0];tau0=float(dt*(j-1+(acf0[j-1]-np.exp(-1))/(acf0[j-1]-acf0[j])))
        rows.append(dict(mean_zero=float(mean),S0=float(S0),S1=float(S1),ratio=float(S0/S1),xi_over_L=float(np.sqrt(max(0,S0/S1-1))/(2*np.pi)),chain_segment_stats=r.tolist(),tau_first_shell=tau,tau_zero=tau0,acf_first=acf.tolist(),acf_zero=acf0))
    return rows

def run(seed,R,rs,n=4,h=.006,burn=4.,sample=8.):
    rng=np.random.default_rng(seed);M=Model(R,rs,n);start=time.time();X=M.initial(rng);film=[];stride=2
    for j in range(round((burn+sample)/h)):
        X=M.step(X,realnoise(rng,n,M.N),h);assert np.isfinite(X).all() and np.max(np.linalg.norm(X,axis=-1))<20
        if j>=round(burn/h) and (j-round(burn/h))%stride==0:
            film.append(X[...,np.r_[M.i0,np.flatnonzero(M.K==9)]].copy())
        if (j+1)%500==0:print(R,seed,j+1,time.time()-start,flush=True)
    film=np.array(film);res=summary(film,h*stride)
    out=dict(scope='finite-burn explicit exponential Euler active development with fixed physical UV rescaling, no actual invariant/continuum error certificate, no confirmation',R=R,κ=M.kap,N=M.N,rs=rs,physical_r=(np.array(rs)/M.kap**2).tolist(),u_eff=M.u,g_eff=M.g,h=h,burn=burn,sample=sample,chains=n,hartree_b=M.b.tolist(),hartree_m=M.m.tolist(),rows=res,seed=seed,elapsed=time.time()-start)
    np.savez_compressed(here/f'active_R{R}_{seed}.npz',film=film);print(json.dumps({k:v for k,v in out.items()if k!='rows'}),flush=True)
    print([(r['xi_over_L'],r['tau_first_shell'],r['tau_zero'])for r in res],flush=True);return out
if __name__=='__main__':
    out=[]
    for R,rs,seed in [(3,[1.],202612270561),(4,[-2.5,-1.5,-.5,.5],202612270562)]:
        out.append(run(seed,R,rs,4,.006,4.,8.));(here/'active_calibration.json').write_text(json.dumps(out,indent=2)+'\n')
