"""Polynomial-exact Jacobi quadrature for first matrix-free Hodge correction.
Floating evaluation is not an outward certificate; degree and formula are exact."""
from passive_mehler_hodge import *
from scipy.special import roots_jacobi
class Jacobi(Mehler):
    def __init__(self,m):
        super().__init__(m);self.V0=1/self.q;self.alpha0=m-1-self.V0.sum()/2;self.s0=self.sums(self.V0)
    def sums(self,V):
        s=np.zeros(N)
        for i,(j,k,f)in enumerate(self.sk.terms):s[N-1-i]=np.dot(f,V[k])
        return s
    def deriv_poly(self,X,v,u,p):
        e=u**np.rint(K/9).astype(int);Y=X*e;w=v*e;F,W=M.field(np.stack([Y,w]))
        if p==3:
            alpha=self.alpha0;s=self.s0;C=alpha*Y;DCw=alpha*w
            Fw=-self.sk.act(Y,w);DCFw=alpha*Fw
        else:
            Vu=e*e/self.q;alpha=Vu.sum()/2;s=-self.sums(Vu);C=alpha*Y-M.modes(F**3)/6;DCw=alpha*w-.5*M.modes(F*F*W)
            Fw=-self.sk.act(Y,w);DCFw=alpha*Fw-.5*M.modes(F*F*M.field(Fw))
        SW=M.field(s*w)
        d=self.sk.act(w,C)+self.sk.act(Y,DCw)-s*M.modes(F*W)
        a=self.factadj(C,w)+DCFw-M.modes(F*SW)
        return e*(d-a)
    def F1C_jacobi(self,X,extra=0):
        v=self.C(X);out=np.zeros_like(X)
        R2=int(np.max(K)/9)
        for p in [3,5]:
            n=(p*R2+2)//2+extra;beta=p*self.m/9-1
            nodes,weights=roots_jacobi(n,0,beta);u=(nodes+1)/2;w=weights*2**(-beta-1)/9
            assert 2*n-1>=p*R2
            # verify all rational analytic power moments through maximum degree
            moments=np.array([np.dot(w,u**k)for k in range(p*R2+1)])
            truth=1/(p*self.m+9*np.arange(p*R2+1))
            err=np.max(abs(moments-truth));assert err<1e-12
            for ui,wi in zip(u,w):out+=wi*self.deriv_poly(X,v,ui,p)
        return out
def run():
    rng=np.random.default_rng(202612270618);X,prop=sample(rng,192);t=time.time();Q=Jacobi(3.5)
    new=Q.F1C_jacobi(X);new1=Q.F1C_jacobi(X[:24],4);old=Q.F1C(X[:24],8);d1=new[:24]-new1;d2=new[:24]-old
    out=dict(scope='actual original passive R3 Gibbs held fields; polynomial-exact Jacobi degree but floating values unpriced; no physical KL',seed=202612270618,n=len(X),proposals=prop,mass=Q.m,R0=stats(np.linalg.norm(Q.R0(X),axis=1)),R1=stats(np.linalg.norm(new,axis=1)),extra_nodes_max=float(np.max(np.linalg.norm(d1,axis=1))),ordinary_mehler_max=float(np.max(np.linalg.norm(d2,axis=1))),elapsed=time.time()-t)
    assert out['extra_nodes_max']<1e-10 and out['ordinary_mehler_max']<1e-6
    (here/'passive_mehler_jacobi.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run()
