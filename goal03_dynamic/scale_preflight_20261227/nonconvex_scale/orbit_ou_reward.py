"""Stationary finite-step time-odd reward: exact OU innovation and stationarity cancellation.
Corrected row-local lag kernel. No continuum or KL certificate; group rotations only estimate mean."""
from nonconvex_coupling import *
from orbit_movie_calibration import group_orbit
class Rewards:
    def __init__(self,C):
        self.C=C;orb,orig=group_orbit(C.model);self.ix=np.r_[orig[None],orb]
        self.q=C.q[orig]
        # frozen old B camera weights (not refitted to new box)
        h0=.004;wi=np.array([-.115,-.195,-.92]);ui=np.array([12,21,48]);ji=81-ui
        self.w=h0*wi/((np.exp(-ui*h0)-np.exp(-ji*h0))/(ji-ui))
        self.rates=[(self.q[2],self.q[0]+2*self.q[1]),(2*self.q[0],2*self.q[1]),(2*self.q[0],2*self.q[2]),(2*self.q[1],2*self.q[2])]
        tri=[0,1,3]
        self.rates.extend([(self.q[i],sum(self.q[j]for j in tri if j!=i))for i in tri])
        self.factor=np.array([(np.exp(-a*C.h)-np.exp(-b*C.h))/(-np.expm1(-(a+b)*C.h))for a,b in self.rates])
    def fg(self,Y):
        a,b,c,l=np.moveaxis(Y[...,self.ix],-1,0)
        p=[abs(z)**2-1/self.q[i]for i,z in enumerate([a,b,c])]
        out=[(c,a*b.conj()**2),(p[0],p[1]),(p[0],p[2]),(p[1],p[2]),(a,b*l),(b,a*l),(l,a*b)]
        return np.stack([x[0]for x in out],axis=-1),np.stack([x[1]for x in out],axis=-1)
    def reward(self,X,Y,U):
        f,g=self.fg(X);F,G=self.fg(Y);f0,g0=self.fg(U);df=F-f0;dg=G-g0
        raw=(g*F-f*G).real
        shift=(self.factor*(f0*dg+g0*df+df*dg)+g*df-f*dg).real
        def compress(v):
            # each 49 orbit positions; 5 fixed-dimensional camera means
            return np.concatenate((v[...,:4],np.sum(v[...,4:]*self.w,axis=-1,keepdims=True)),axis=-1)
        raw=compress(raw);shift=compress(shift)
        return np.concatenate([raw[:,0],raw[:,1:].mean(1),shift[:,0],shift[:,1:].mean(1)],axis=-1)
def pair(C,X,Y,rng):
    z=realnoise(rng,len(X),C.N);d=C.a*(X-Y)/C.c;norm=np.linalg.norm(d,axis=1);small=(norm<2.5)|(rng.random(len(X))<.1)
    logratio=-np.sum((z.conj()*d).real,axis=1)-norm**2/2
    meet=small&(np.log(rng.random(len(X)))<np.minimum(0,logratio));e=d/np.maximum(norm,1e-300)[:,None];z2=z.copy();im=small&~meet
    z2[im]-=2*np.sum((z[im].conj()*e[im]).real,axis=1)[:,None]*e[im]
    u1=C.a*X+C.c*z;u2=C.a*Y+C.c*z2;u2[meet]=u1[meet]
    Xn,Yn=np.split(C.solve(np.concatenate([u1,u2])),2);Yn[meet]=Xn[meet];return Xn,Yn,u1,u2
def run(seed=202612270579,n=24,h=.008,r=-1.25,kt=1.2,mt=4.0):
    C=Chain(r,h);W=Rewards(C);rng=np.random.default_rng(seed);start=time.time();k=round(kt/h);m=round(mt/h)
    X0=C.initial(rng,n);Y=C.initial(rng,n);X=C.prop(X0,rng);tau=np.zeros(n,int);base=np.zeros((n,20));corr=base.copy()
    for j in range(1,round((mt+10)/h)+1):
        eq=np.all(X==Y,axis=1);tau[(tau==0)&eq]=j
        if j>m and np.all(tau>0):break
        if np.all(tau>0):
            u1=C.a*X+C.c*realnoise(rng,n,C.N);Xn=C.solve(u1);Yn=Xn.copy();u2=u1
        else:Xn,Yn,u1,u2=pair(C,X,Y,rng)
        # lag correction applies to the outgoing transition reward at base X_j
        if k<=j<=m:base+=W.reward(X,Xn,u1)/(m-k+1)
        if j>k and not np.all(tau>0):
            corr+=min(1,(j-k)/(m-k+1))*(W.reward(X,Xn,u1)-W.reward(Y,Yn,u2))
        X,Y=Xn,Yn
        if j%round(1/h)==0:print(seed,j*h,np.count_nonzero(tau),time.time()-start,flush=True)
    assert np.all(tau>0) and j>m
    H=base+corr;np.savez_compressed(here/f'orbit_ou_reward_{seed}.npz',H=H,base=base,corr=corr,tau=tau)
    mu=H.mean(0);se=H.std(0,ddof=1)/np.sqrt(n)
    out=dict(scope='unbiased stationary reward of row-local implicit numerical kernel; one-step exact reference OU correction; no continuum or matched camera frame; rotations mean only',seed=seed,n=n,h=h,r=r,tau=tau.tolist(),frozen_B_weights=W.w.tolist(),feature_order=['Ares','Aab','Aac','Abc','Bweighted'],estimator_order=['raw_fixed','raw_orbit','OU_fixed','OU_orbit'],mean=mu.reshape(4,5).tolist(),SE=se.reshape(4,5).tolist(),variance_gain=((se[:5]/se.reshape(4,5))**2).tolist(),elapsed=time.time()-start)
    (here/'orbit_ou_reward.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
if __name__=='__main__':run()
