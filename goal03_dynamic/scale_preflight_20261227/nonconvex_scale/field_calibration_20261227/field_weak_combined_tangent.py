"""Direct single combined direction v=b+c e0, generic analytic differentiation.
Coefficients in g and g²; equivalent to full bivariate coefficients evaluated
on H=cg, without subtracting individually large terms after integration.
"""
from field_weak_second_tangent import *
class WeakCombined(WeakSecond):
    def __init__(self,R,r,h,c):
        super().__init__(R,r,h);self.Hprime=c
    def half_combined(self,X,V,W):
        dt=self.h/2;B=self.b0(X);return V+dt*B,W+dt*self.unit_active_derivative(X,V+dt/2*B)
    def second_source(self,F,V):
        return -.5*self.model.u*self.model.modes(F*self.model.field(V)**2)
    def step_combined(self,X,V,W,z,tol=1e-12):
        U,S=self.half_combined(X,V,W);F=self.model.field(X)
        Y=self.solve(self.a*X+self.beta*self.D(X)+self.c*z,tol=tol);FY=self.model.field(Y)
        rhs=self.a*U+self.beta*self.dd(F,U)
        rhs[...,self.model.i0]+=2*self.beta[self.model.i0]*self.Hprime
        T=self.solve_tan(Y,rhs)
        rhs2=self.a*S+self.beta*(self.dd(F,S)+self.second_source(F,U)+self.second_source(FY,T))
        Q=self.solve_tan(Y,rhs2);T,Q=self.half_combined(Y,T,Q)
        return Y,T,Q
def audit():
    rng=np.random.default_rng(202612270925);R=3;r=1.3109702761792865;h=.004;c=-112.1878938557258
    C=WeakCombined(R,r,h,c);B=WeakSecond(R,r,h);X=C.initial(rng,3);Y=X.copy();V=np.zeros_like(X);W=V.copy()
    U=np.zeros((2,*X.shape),complex);T=np.zeros((3,*X.shape),complex)
    for j in range(10):
        z=realnoise(rng,len(X),C.N);X,V,W=C.step_combined(X,V,W,z);Y,U,T=B.step_weak(Y,U,T,z)
    e=[float(np.max(abs(X-Y))),float(np.max(abs(V-U[0]-c*U[1]))),float(np.max(abs(W-T[0]-c*T[1]-c*c*T[2])))]
    assert e[0]<1e-12 and e[1]<1e-7 and e[2]<1e-7
    from bounded_closure_witness_tangent import coefficients
    x=rng.normal(size=(3,5,3))+1j*rng.normal(size=(3,5,3));a=rng.normal(size=(2,*x.shape));b=rng.normal(size=(3,*x.shape))
    v=a[0]+c*a[1];w=b[0]+c*b[1]+c*c*b[2]
    aud=[]
    for name in ['A','B']:
        f=coefficients(x,a,b,name);q=coefficients(x,np.stack([v,np.zeros_like(v)]),np.stack([w,np.zeros_like(w),np.zeros_like(w)]),name)
        err=[float(np.max(abs(q[1]-f[1]-c*f[2]))),float(np.max(abs(q[3]-f[3]-c*f[4]-c*c*f[5])))]
        assert max(err)<1e-8;aud.append(err)
    out=dict(scope='ten artificial steps direct direction vs algebraic bivariate sum; no new physical trajectories',seed=202612270925,state_errors=e,witness_errors=aud)
    (here/'field_weak_combined_tangent_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':audit()
