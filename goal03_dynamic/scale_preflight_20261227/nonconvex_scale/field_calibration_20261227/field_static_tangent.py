"""Pathwise parameter tangent of the same field Strang root, for static Jacobian design.
Not a gate, no arrow objective. Differentiates the implicit root, not stopping iterations."""
from field_strang_validation import *
def dot(x,y):return np.sum((x.conj()*y).real,axis=-1)
class FieldTangent(FieldStrang):
    def da(self,X,V):
       M=self.model;F,KF=M.field(np.stack([X,X*M.K]));FV,KV=M.field(np.stack([V,V*M.K]))
       # derivative of physical gradient-square Fourier projection.
       D=M.g*(M.modes(FV*KF+F*KV)-M.K*M.modes(F*FV))
       B=M.g*(M.modes(F*KF)-.5*M.K*M.modes(F*F));s=1+dot(X,X);d=1+self.h**2*s*s
       ds=4*self.h**2*s*dot(X,V)
       return B/d[...,None],D/d[...,None]-B*ds[...,None]/d[...,None]**2
    def half_tan(self,X,V):
       B,dB=self.da(X,V);h2=self.h/2
       Z=X+h2/2*B;W=V+h2/2*dB
       A,dA=self.da(Z,W);return X+h2*A,V+h2*dA
    def dd(self,F,V):
       M=self.model;return (M.m[0]-self.r)*V-M.u*M.modes(F*F*M.field(V))/2
    def param_deriv(self,X):
       # leading axis r,H; same model/noise, two independent sensitivity RHS.
       d=np.zeros((2,*X.shape),complex);d[0]=-X;d[1,:,self.model.i0]=1
       return d
    def solve_tan(self,Y,rhs,tol=1e-11):
       F=self.model.field(Y);she=rhs.shape;V=rhs.copy()
       # SPD preconditioned CG on beta^-1 - D'(Y), residual is beta-scaled root derivative.
       def A(v):return v/self.beta-self.dd(F,v)
       b=rhs/self.beta;r=b-A(V);z=self.beta*r;p=z.copy();rz=dot(r,z)
       for it in range(80):
          flag=np.linalg.norm(self.beta*r,axis=-1)>tol
          if not flag.any():break
          Ap=A(p);den=dot(p,Ap);assert np.all(den[flag]>0);a=np.divide(rz,den,out=np.zeros_like(rz),where=flag)
          V+=a[...,None]*p;r-=a[...,None]*Ap;z=self.beta*r;rz2=dot(r,z);bb=np.divide(rz2,rz,out=np.zeros_like(rz),where=flag);p=z+bb[...,None]*p;rz=rz2
       res=float(np.max(np.linalg.norm(V-self.beta*self.dd(F,V)-rhs,axis=-1)));assert res<tol*1.1
       self.tan_res=max(getattr(self,'tan_res',0.),res);return V
    def step_tan(self,X,V,z,tol=1e-12):
       Z,U=self.half_tan(X,V)
       # da broadcasts X with two tangent channels; verify identical primal half outputs.
       if Z.ndim==3:
          assert np.max(abs(Z-Z[0]))<1e-13;Z=Z[0]
       F=self.model.field(Z);Y=self.solve(self.a*Z+self.beta*self.D(Z)+self.c*z,tol=tol)
       rhs=self.a*U+self.beta*(self.dd(F,U)+self.param_deriv(Z)+self.param_deriv(Y))
       T=self.solve_tan(Y,rhs);Y2,T2=self.half_tan(Y,T)
       if Y2.ndim==3:
          assert np.max(abs(Y2-Y2[0]))<1e-13;Y2=Y2[0]
       return Y2,T2
    def step_precise(self,X,z):
       Z=self.half(X);return self.half(self.solve(self.a*Z+self.beta*self.D(Z)+self.c*z,tol=1e-12))
def audit():
 rng=np.random.default_rng(202612270793);rows=[]
 for R,r,H in [(3,1.45,-2.30),(4,-.078,-4.12),(5,-1.58,-7.77)]:
    C=FieldTangent(R,r,H,.004);X=C.initial(rng,3);V=np.zeros((2,*X.shape),complex);Z=X.copy();eps=2e-5;FD=[]
    for j in range(2):
       a=np.array([r,H]);a[j]+=eps;P=FieldTangent(R,*a,.004);a[j]-=2*eps;M=FieldTangent(R,*a,.004);FD.append((P,M,X.copy(),X.copy()))
    for _ in range(5):
       z=realnoise(rng,len(X),C.N);X,V=C.step_tan(X,V,z);Z=C.step_precise(Z,z)
       FD=[(P,M,P.step_precise(Y,z),M.step_precise(W,z))for P,M,Y,W in FD]
    d=np.array([(Y-W)/(2*eps)for P,M,Y,W in FD]);err=np.max(abs(d-V));pr=np.max(abs(X-Z));assert err<2e-6 and pr<1e-10
    rows.append(dict(R=R,steps=5,max_primal_replay_error=float(pr),max_tangent_FD_error=float(err),max_implicit_tangent_residual=C.tan_res))
 out=dict(scope='short artificial parameter tangent audit against centered finite difference, not stationary derivative or certification',seed=202612270793,rows=rows)
 (here/'field_static_tangent_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':audit()
