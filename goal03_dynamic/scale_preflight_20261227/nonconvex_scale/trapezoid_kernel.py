"""Linearly exact additive-noise trapezoidal kernel; row-local solve.
Gaussian preimage distribution, exact transformed Lyapunov identity."""
from nonconvex_coupling import *
class TrapChain(Chain):
    def __init__(self,r=-1.25,h=.008):
        super().__init__(r,h)
        self.beta=self.beta/2
        self.A=1/self.beta-self.q
        self.alpha=self.A.min()-self.L
        assert self.alpha>0
    def mean(self,X):return self.a*X+self.beta*self.D(X)
    def prop(self,X,rng):return self.solve(self.mean(X)+self.c*realnoise(rng,len(X),self.N))
    def transform(self,X):return X-self.beta*self.D(X)
def step_trap(C,X,Y,z,rng):
    # Actual proposal mean includes old defect; OU reference preimage does NOT.
    mx=C.mean(X);u1=mx+C.c*z;U=C.a*X+C.c*z
    if np.all(X==Y):
        Xn=C.solve(u1);return Xn,Xn.copy(),U,U.copy()
    my=C.mean(Y);d=(mx-my)/C.c;norm=np.linalg.norm(d,axis=1);small=(norm<2.5)|(rng.random(len(X))<.1)
    logratio=-np.sum((z.conj()*d).real,axis=1)-norm**2/2;meet=small&(np.log(rng.random(len(X)))<np.minimum(0,logratio))
    e=d/np.maximum(norm,1e-300)[:,None];z2=z.copy();im=small&~meet
    z2[im]-=2*np.sum((z[im].conj()*e[im]).real,axis=1)[:,None]*e[im]
    z2[meet]=z[meet]+d[meet]
    u2=my+C.c*z2;u2[meet]=u1[meet];V=C.a*Y+C.c*z2
    Xn,Yn=np.split(C.solve(np.concatenate([u1,u2])),2);Yn[meet]=Xn[meet];return Xn,Yn,U,V
if __name__=='__main__':
    C=TrapChain();rng=np.random.default_rng(202612270586);X=C.initial(rng,32);D=C.D(X);B=D-C.q*X
    v=C.transform(X)/C.c;w=C.mean(X)/C.c
    lhs=np.sum(abs(w)**2-abs(v)**2,axis=1);rhs=np.sum((X.conj()*B).real,axis=1)
    print('on-state exact algebra diagnostic max residual',np.max(abs(lhs-rhs)))
    assert np.max(abs(lhs-rhs))<1e-10
    U=C.mean(X)+C.c*realnoise(rng,len(X),C.N);Y=C.solve(U);Z=np.concatenate([C.solve(U[i:i+1])for i in range(len(U))])
    assert np.array_equal(Y,Z)
    out=dict(seed=202612270586,h=C.h,lyapunov_identity_max_residual=float(np.max(abs(lhs-rhs))),row_single_equal=True,minimum_monotone_alpha=float(C.alpha),max_residual=C.maxres)
    (here/'trapezoid_kernel_audit.json').write_text(json.dumps(out,indent=2)+'\n')
