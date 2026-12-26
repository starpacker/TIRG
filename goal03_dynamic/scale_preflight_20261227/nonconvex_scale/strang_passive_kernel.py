"""Second-order scalable symmetric deterministic active half-steps +
passive stochastic trapezoid. Tamer O(h²), physical external source stays zero.
Constant Gaussian preimage permits exact lag coupling."""
from split_passive_kernel import *
class StrangChain(SplitChain):
    def __init__(self,R=5,r=-1.,h=.004):
        super().__init__(R,r,h)
        self.beta/=2;self.A=1/self.beta-self.q;self.alpha=self.A.min()-self.L;assert self.alpha>0
    def active_tame(self,X):
        return self.active(X)/(1+self.h**2*(1+np.sum(abs(X)**2,axis=1))[:,None]**2)
    def half(self,X):
        # explicit midpoint order2 deterministic substep of the h-dependent tamed vector field
        h2=self.h/2
        return X+h2*self.active_tame(X+h2/2*self.active_tame(X))
    def mean_passive(self,X):
        return self.a*X+self.beta*self.D(X)
    def mean(self,X):
        return self.mean_passive(self.half(X))
    def prop(self,X,rng):
        return self.half(self.solve(self.mean(X)+self.c*realnoise(rng,len(X),self.N)))
    def pair(self,X,Y,rng,threshold=2.5):
        z=realnoise(rng,len(X),self.N);mx=self.mean(X);my=self.mean(Y);d=(mx-my)/self.c;norm=np.linalg.norm(d,axis=1);small=(norm<threshold)|(rng.random(len(X))<.1)
        meet=small&(np.log(rng.random(len(X)))<np.minimum(0,-np.sum((z.conj()*d).real,axis=1)-norm**2/2));e=d/np.maximum(norm,1e-300)[:,None];z2=z.copy();im=small&~meet;z2[im]-=2*np.sum((z[im].conj()*e[im]).real,axis=1)[:,None]*e[im]
        u1=mx+self.c*z;u2=my+self.c*z2;u2[meet]=u1[meet]
        Xn,Yn=np.split(self.half(self.solve(np.concatenate([u1,u2]))),2);Yn[meet]=Xn[meet];return Xn,Yn,meet,norm
if __name__=='__main__':
 C=StrangChain();rng=np.random.default_rng(202612270599);X=C.initial(rng,8);z=realnoise(rng,len(X),C.N);u=C.mean(X)+C.c*z;Y=C.half(C.solve(u));assert np.array_equal(Y,np.concatenate([C.half(C.solve(v[None]))for v in u]))
 out=dict(seed=202612270599,R=5,h=.004,passive_alpha=float(C.alpha),residual=C.maxres,deterministic_single_batch_equal=True)
 (here/'strang_kernel_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
