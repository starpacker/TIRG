"""Analytic first/second derivatives of passive Strang map in g,H at zero.
Generic differentiation of actual two mathematical parameters; no physical movie acquisition.
Coefficients of g,H,g^2,gH,H^2, not raw second derivatives.
"""
from R4_centered_response_replay import RobustCentered
from field_static_tangent import *
class WeakSecond(RobustCentered):
    def unit_active_derivative(self,X,V):
        M=self.model;F,KF=M.field(np.stack([X,X*M.K]));FV,KV=M.field(np.stack([V,V*M.K]))
        DB=M.modes(FV*KF+F*KV)-M.K*M.modes(F*FV)
        B=M.modes(F*KF)-.5*M.K*M.modes(F*F)
        s=1+dot(X,X);den=1+self.h**2*s*s;ds=4*self.h**2*s*dot(X,V)
        return DB/den[...,None]-B*ds[...,None]/den[...,None]**2
    def half_weak(self,X,V,W):
        delta=self.h/2;B=self.b0(X);U=V.copy();mid=V.copy();mid[0]+=delta/2*B
        dB=self.unit_active_derivative(X,mid);U[0]+=delta*B
        T=W.copy();T[0]+=delta*dB[0];T[1]+=delta*dB[1]
        return U,T
    def fields_2(self,F,V):
        Z=self.model.field(V); P=np.stack([.5*Z[0]**2,Z[0]*Z[1],.5*Z[1]**2])
        return -self.model.u*self.model.modes(F*P)
    def step_weak(self,X,V,W,z,tol=1e-12):
        U,S=self.half_weak(X,V,W);F=self.model.field(X)
        Y=self.solve(self.a*X+self.beta*self.D(X)+self.c*z,tol=tol);FY=self.model.field(Y)
        rhs=self.a*U+self.beta*self.dd(F,U);rhs[1,:,self.model.i0]+=2*self.beta[self.model.i0]
        T=self.solve_tan(Y,rhs)
        rhs2=self.a*S+self.beta*(self.dd(F,S)+self.fields_2(F,U)+self.fields_2(FY,T))
        Q=self.solve_tan(Y,rhs2)
        T,Q=self.half_weak(Y,T,Q)
        return Y,T,Q
def audit():
    rng=np.random.default_rng(202612270897);R=3;r=1.3109702761792865;h=.004;eps=5e-4;C=WeakSecond(R,r,h)
    X=C.initial(rng,3);V=np.zeros((2,*X.shape),complex);W=np.zeros((3,*X.shape),complex)
    grid=[(0,0),(1,0),(-1,0),(0,1),(0,-1),(1,1),(1,-1),(-1,1),(-1,-1)];A={}
    for g,H in grid:
        P=FieldTangent(R,r,H*eps,h);P.model.g=g*eps;A[g,H]=(P,X.copy())
    for _ in range(3):
        z=realnoise(rng,len(X),C.N);X,V,W=C.step_weak(X,V,W,z)
        A={k:(P,P.step_precise(Y,z))for k,(P,Y)in A.items()}
    f=lambda g,H:A[g,H][1]
    F=np.stack([(f(1,0)-f(-1,0))/(2*eps),(f(0,1)-f(0,-1))/(2*eps)])
    S=np.stack([(f(1,0)+f(-1,0)-2*f(0,0))/(2*eps**2),(f(1,1)-f(1,-1)-f(-1,1)+f(-1,-1))/(4*eps**2),(f(0,1)+f(0,-1)-2*f(0,0))/(2*eps**2)])
    e0=float(np.max(abs(X-f(0,0))));e1=float(np.max(abs(V-F)));e2=float(np.max(abs(W-S)));assert e0<1e-10 and e1<1e-6 and e2<1e-5
    out=dict(scope='3-step artificial finite differences of analytic discrete tangent, no stationary or camera data',seed=202612270897,eps=eps,max_primal_error=e0,max_first_error=e1,max_second_coefficient_error=e2)
    (here/'field_weak_second_tangent_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':audit()
