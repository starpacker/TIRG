"""Effective (g,H) tangent at g=H=0; static calibration only.
No arrow, no R6, no kernel change or physical comparison.
"""
from field_static_tangent import *
class PassiveAnchor(FieldTangent):
    def __init__(self,R,r,h):
        super().__init__(R,r,0.,h);self.model.g=0.
    def half(self,X):return X
    def b0(self,X):
        M=self.model;F,KF=M.field(np.stack([X,X*M.K]))
        return (M.modes(F*KF)-.5*M.K*M.modes(F*F))/(1+self.h**2*(1+dot(X,X))[:,None]**2)
    def step_static_tangent(self,X,V,z,tol=1e-12):
        # V[0] = dX/dg_eff; V[1] = dX/dH_eff. At g=0 the primal half-map
        # is identity and its direct g derivative is (h/2)*b0(X).
        U=V.copy();U[0]+=self.h/2*self.b0(X)
        F=self.model.field(X);Y=self.solve(self.a*X+self.beta*self.D(X)+self.c*z,tol=tol)
        rhs=self.a*U+self.beta*self.dd(F,U)
        rhs[1,:,self.model.i0]+=2*self.beta[self.model.i0]
        T=self.solve_tan(Y,rhs);T[0]+=self.h/2*self.b0(Y)
        return Y,T
def audit():
    rng=np.random.default_rng(202612270795);rows=[]
    for R,r in [(3,1.45),(4,-.078),(5,-1.58)]:
        h=.004;C=PassiveAnchor(R,r,h);X=C.initial(rng,3);V=np.zeros((2,*X.shape),complex);Z=X.copy();eps=1e-5
        FD=[]
        for j in range(2):
            P=FieldTangent(R,r,eps if j==1 else 0.,h);M=FieldTangent(R,r,-eps if j==1 else 0.,h)
            P.model.g=eps if j==0 else 0.;M.model.g=-eps if j==0 else 0.
            FD.append((P,M,X.copy(),X.copy()))
        for _ in range(5):
            z=realnoise(rng,len(X),C.N);X,V=C.step_static_tangent(X,V,z);Z=C.step_precise(Z,z)
            FD=[(P,M,P.step_precise(Y,z),M.step_precise(W,z))for P,M,Y,W in FD]
        D=np.array([(Y-W)/(2*eps)for P,M,Y,W in FD]);err=float(np.max(abs(D-V)));pr=float(np.max(abs(X-Z)))
        assert err<2e-7 and pr<1e-10
        rows.append(dict(R=R,r=r,steps=5,max_primal_error=pr,max_tangent_FD_error=err,max_tangent_implicit_residual=C.tan_res))
    out=dict(scope='artificial short finite-grid derivative audit, not stationary response',rows=rows)
    (here/'field_passive_anchor_tangent_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':audit()
