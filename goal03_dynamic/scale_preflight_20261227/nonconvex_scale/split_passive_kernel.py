"""Arbitrary finite cutoff: linearly exact passive-implicit, active-explicit Gaussian preimage.
Original physical external field zero. Robust first-order stationary kernel."""
from nonconvex_coupling import *
class SplitChain(Chain):
    def __init__(self,R=5,r=-1.,h=.004):
        self.model=Model(R,[r],1);self.q=self.model.q[0,0];self.h=h;self.r=r
        self.a=np.exp(-self.q*h);self.beta=-np.expm1(-self.q*h)/self.q;self.c=np.sqrt(-np.expm1(-2*self.q*h)/self.q)
        self.A=self.a/self.beta;self.N=len(self.q);self.L=max(0.,-r);self.alpha=self.A.min()-self.L;assert self.alpha>0
        self.it=0;self.maxres=0.
    def D(self,X):
        F=self.model.field(X)
        return (self.model.m[0]-self.r)*X-self.model.u*self.model.modes(F**3)/6
    def active(self,X):
        F,KF=self.model.field(np.stack([X,X*self.model.K]));sq,ab=self.model.modes(np.stack([F*F,F*KF]))
        return self.model.g*(ab-.5*self.model.K*sq)
    def mean(self,X):return self.a*X+self.beta*self.active(X)
    def prop(self,X,rng):return self.solve(self.mean(X)+self.c*realnoise(rng,len(X),self.N))
    def pair(self,X,Y,rng,threshold=2.5):
        z=realnoise(rng,len(X),self.N);mx=self.mean(X);my=self.mean(Y);d=(mx-my)/self.c;norm=np.linalg.norm(d,axis=1);small=(norm<threshold)|(rng.random(len(X))<.1)
        meet=small&(np.log(rng.random(len(X)))<np.minimum(0,-np.sum((z.conj()*d).real,axis=1)-norm**2/2))
        e=d/np.maximum(norm,1e-300)[:,None];z2=z.copy();im=small&~meet;z2[im]-=2*np.sum((z[im].conj()*e[im]).real,axis=1)[:,None]*e[im];z2[meet]=z[meet]+d[meet]
        u1=mx+self.c*z;u2=my+self.c*z2;u2[meet]=u1[meet]
        Xn,Yn=np.split(self.solve(np.concatenate([u1,u2])),2);Yn[meet]=Xn[meet];return Xn,Yn,meet,norm
def run(seed=202612270598,R=5,r=-1.,h=.004,n=24,lag=.016,kt=1.6,mt=4.):
    C=SplitChain(R,r,h);rng=np.random.default_rng(seed);start=time.time();k=round(kt/lag);m=round(mt/lag);steps=round(lag/h);shell=C.model.K==9;i0=C.model.i0;b=C.model.b[0]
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
    out=dict(scope='first-order split passive-implicit active-explicit fixed numerical invariant lag estimator; no physical continuum certificate',seed=seed,R=R,r=r,h=h,n=n,tau=tau.tolist(),mean=mu.tolist(),SE=(H.std(0,ddof=1)/np.sqrt(n)).tolist(),S0=float(S0),S1=float(mu[2]),ratio=float(ratio),ratio_SE=float(rs.std(ddof=1)/np.sqrt(n)),xi_over_L=float(np.sqrt(max(0,ratio-1))/(2*np.pi)),base_mean=base.mean(0).tolist(),correction_mean=corr.mean(0).tolist(),elapsed=time.time()-start)
    (here/'split_R5_invariant.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'split_R5_{seed}.npz',H=H,base=base,corr=corr,tau=tau)
    print(json.dumps(out),flush=True)
if __name__=='__main__':run()
