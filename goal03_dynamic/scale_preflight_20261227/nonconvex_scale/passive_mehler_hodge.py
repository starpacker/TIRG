"""Matrix-free Gaussian Hodge correction for actual passive R3.
Mehler quadrature diagnostics only, no outward integration or physical KL."""
from passive_hodge_trial import *
from numpy.polynomial.legendre import leggauss
from pathlib import Path
def dot(a,b):return np.sum((a.conj()*b).real,axis=-1)
class Mehler:
    def __init__(self,m=2.974):
        self.m=m;self.q=K+m;self.sk=Skew(m)
        self.adjterms=[]
        for k,(i,j)in enumerate(triad):
            Bi=(K[j]+K[k]-K[i])/2;Bj=(K[i]+K[k]-K[j])/2
            f=-2*(Bi-Bj)/(self.q[i]+self.q[j]+self.q[k])
            self.adjterms.append((i,j,f))
    def factadj(self,C,w):
        out=np.zeros_like(C)
        for k,(i,j,f)in enumerate(self.adjterms):out[:,N-1-k]=np.sum(w[:,i]*C[:,j]*f,axis=-1)
        return out
    def stats(self,t):
        e=np.exp(-self.q*t);V=-np.expm1(-2*self.q*t)/self.q;s=np.zeros(N)
        for i,(j,k,f)in enumerate(self.sk.terms):s[N-1-i]=np.dot(f,V[k])
        return e,self.m-1-V.sum()/2,s
    def A(self,X,t):
        e,alpha,s=self.stats(t);Y=X*e;F=M.field(Y);C=alpha*Y-M.modes(F**3)/6
        cross=-.5*s*M.modes(F*F);cross[:,i0]+=alpha*s[i0]
        return self.sk.act(Y,C)+cross
    def derivs(self,X,v,t):
        e,alpha,s=self.stats(t);Y=X*e;w=v*e;F,W,SW=M.field(np.stack([Y,w,s*w]));C=alpha*Y-M.modes(F**3)/6
        DCw=alpha*w-.5*M.modes(F*F*W)
        d=self.sk.act(w,C)+self.sk.act(Y,DCw)-s*M.modes(F*W)
        Fw=-self.sk.act(Y,w);FW=M.field(Fw);a=self.factadj(C,w)+alpha*Fw-.5*M.modes(F*F*FW)-M.modes(F*SW)
        # Mehler W integrand is -e times A, including e in inner derivative as above
        return -e*d,-e*a
    def C(self,X):
        return (self.m-1)*X-M.modes(M.field(X)**3)/6
    def R0(self,X):
        return -self.sk.act(X,self.C(X))
    def F1C(self,X,n):
        # split rate scales: exact integrand sum of decaying exponentials; unpriced quadrature only
        v=self.C(X);out=np.zeros_like(X);nodes,weights=leggauss(n)
        intervals=[0,.004,.015,.05,.16,.5,1.5,5.,12.]
        for lo,hi in zip(intervals,intervals[1:]):
            for x,w in zip(nodes,weights):
                t=(hi+lo)/2+(hi-lo)*x/2;d,a=self.derivs(X,v,t);out+=(a-d)*(hi-lo)*w/2
        return out
def run():
    rng=np.random.default_rng(202612270617);X,p=sample(rng,96);t=time.time();rows=[]
    for mass in [1.75,2.5,2.974,3.5]:
        Q=Mehler(mass);v=realnoise(rng,4,N);w=realnoise(rng,4,N);xx=X[:4];tt=.016;ee=np.exp(-Q.q*tt);d,a=Q.derivs(xx,v,tt);dp,ap=Q.derivs(xx,w,tt)
        # both directional and adjoint test independently against finite diff
        eps=1e-5;fd=-ee*(Q.A(xx+eps*v,tt)-Q.A(xx-eps*v,tt))/(2*eps)
        ea=np.max(abs(dot(d,w)-dot(v,ap)));ed=np.max(abs(d-fd));assert ea<1e-6 and ed<1e-5
        coarse=Q.F1C(X,4);fine=Q.F1C(X,8);R0=Q.R0(X);r1=-fine;diff=fine-coarse
        row=dict(mass=mass,adjoint_error=float(ea),directional_error=float(ed),R0=stats(np.linalg.norm(R0,axis=1)),R1=stats(np.linalg.norm(r1,axis=1)),coarse_fine=stats(np.linalg.norm(diff,axis=1)))
        rows.append(row);print(row,time.time()-t,flush=True)
    out=dict(scope='original actual passive Gibbs held fields; matrix-free Gaussian Hodge correction with unpriced Mehler quadrature; no physical camera coefficient',seed=202612270617,n=96,proposals=p,rows=rows,elapsed=time.time()-t)
    (here/'passive_mehler_hodge.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__':run()
