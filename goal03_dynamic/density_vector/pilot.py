"""Preliminary spectral test of the site bound. No physical field sampling."""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
m=2.974;b=.824;S=3.269141539776449;T=123-m*S
def op(A,D,B,nu,shift=0,active=0,h=.22,dr=.36,L=20,R=40,drive=.02,bias=0,coef=0):
    x=np.arange(-L,L+h*.01,h)
    r=np.arange(dr,R,dr)
    def kinetic(n,s,t,d):
        y=np.arange(n)
        return (sp.diags([-np.ones(n-1),np.full(n,2.),-np.ones(n-1)],[-1,0,1])/d**2+sp.diags(s))*t
    Kx=kinetic(len(x),(x-b)**2/(4*S*S)-1/(2*S),nu*(m*S)**2/A,h)
    Kg=kinetic(len(r),r*r*(3/T)**2/4-9/(2*T),nu*(T/3)**2/D,dr)
    y=x-b
    a=(m-1)*x/2-m*b/2-x**3/12+drive*T/2
    ap=(m-1)/2-x*x/4
    V=(m*y*a-123*ap)[:,None]+(ap+active*(x-shift)**2+coef*x+bias)[:,None]*r[None,:]**2
    H=sp.kronsum(Kg,Kx)-sp.diags(V.ravel())
    ans,w=sla.eigsh(H,k=1,which='SA',tol=1e-7)
    a2=w[:,0].reshape(V.shape)**2
    return -ans[0]/(1-nu),x@a2.sum(axis=1),x**2@a2.sum(axis=1),r**2@a2.sum(axis=0)
if __name__=='__main__':
 for D in [1/(2*m),1/(9+m),1/(25+m),1/(60+m)]:
    for nu in [.55,.72,.84]:
        print(D,nu,op(1,D,0,nu,h=.4,dr=.65),flush=True)
