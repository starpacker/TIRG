"""Direct weak combined tangent along stored passive path in either chronology.
Known passive state transition X→Y, no additional stochastic solve required.
Numerical reverse path is not assumed to be exact reversible discrete law.
"""
from field_weak_combined_tangent import *
class KnownBaseCombined(WeakCombined):
    def step_known(self,X,Y,V,W):
        U,S=self.half_combined(X,V,W);F=self.model.field(X);FY=self.model.field(Y)
        rhs=self.a*U+self.beta*self.dd(F,U)
        rhs[...,self.model.i0]+=2*self.beta[self.model.i0]*self.Hprime
        T=self.solve_tan(Y,rhs)
        rhs2=self.a*S+self.beta*(self.dd(F,S)+self.second_source(F,U)+self.second_source(FY,T))
        Q=self.solve_tan(Y,rhs2)
        return self.half_combined(Y,T,Q)
    def innovation(self,X,Y):
        return (Y-self.a*X-self.beta*(self.D(X)+self.D(Y)))/self.c
def audit():
    rng=np.random.default_rng(202612270951);c=-112.1878938557258;r=1.3109702761792865
    C=KnownBaseCombined(3,r,.004,c);B=WeakCombined(3,r,.004,c)
    X=C.initial(rng,3);V=np.zeros_like(X);W=np.zeros_like(X);U=V.copy();T=W.copy();states=[X.copy()]
    e=[];err_noise=[]
    for _ in range(12):
        z=realnoise(rng,len(X),C.N);Y,V,W=B.step_combined(X,V,W,z);U,T=C.step_known(X,Y,U,T)
        e.append([float(np.max(abs(V-U))),float(np.max(abs(W-T)))])
        err_noise.append(float(np.max(abs(z-C.innovation(X,Y)))))
        states.append(Y);X=Y
    # Reverse stored artificial transitions: recovered innovation reproduces the
    # same known-base derivative algebra, not the time-reversal law of the integrator.
    U=np.zeros_like(X);T=U.copy();V=U.copy();W=U.copy();rev=[]
    for j in range(12,0,-1):
        X,Y=states[j],states[j-1];z=C.innovation(X,Y)
        Y1,V,W=B.step_combined(X,V,W,z);U,T=C.step_known(X,Y,U,T)
        rev.append([float(np.max(abs(Y-Y1))),float(np.max(abs(U-V))),float(np.max(abs(T-W)))])
    e=np.max(e,axis=0);rev=np.max(rev,axis=0)
    assert max(e)<1e-12 and max(rev)<1e-8 and max(err_noise)<1e-9
    out=dict(scope='12 artificial known-base forward and reconstructed reverse transitions; no physical stationary data, no exact discrete reversibility claim',seed=202612270951,forward_tangent_errors=e.tolist(),recovered_innovation_error=max(err_noise),reverse_transition_and_tangent_errors=rev.tolist())
    Path('field_weak_combined_known_base_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':audit()
