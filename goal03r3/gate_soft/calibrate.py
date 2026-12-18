"""Small deterministic algebra tests. No RNG, noise, trajectories or proposals."""
from majorant import *
from test_product import check
from scipy.optimize import minimize_scalar
def preflight():
    y,z,t=np.indices((13,)*3)*2*np.pi/13
    x=1.12+.5*np.cos(y+2*z)-np.sin(2*y-t)+.3*np.cos(3*t)
    u=-.23+np.sin(t)+.1*np.sin(2*z-2*y)+.91*np.cos(2*t-z)
    def q(v):return inv(Q*freq(v))
    def pr(v):return inv(freq(v))
    def G(v):return q(v)+pr(v**3)/6
    def U(v):return np.mean(v*q(v))/2+np.mean(v**4)/24
    def H(v,w):return U(v)-U(w)+np.mean((w-v+.001*G(v))**2-(v-w+.001*G(w))**2)/.004
    def T(v):
        g=G(v)
        return np.array([np.mean(g*(1+v*v/2)),np.mean(g*v)/2+.5+np.mean(v*v)/2+np.mean(pr(v*v)**2)/8,
             np.mean(2*v/3+5*v**3/18),1/6+5*np.mean(v*v)/24,np.mean(v)/12,1/72])
    X,Y=T(x),T(u)
    g=G(x)
    err=0
    for j in range(64):
        for sign in (-1,1):
            a=sign*2.28/2.68*(1-.99732**j)
            b=.99732*a+sign*.00228
            d=b-a; v=u-x
            t=((2*b+2*d)*v**3+6*d*(x+b)*v*v+(6*d*d*(x+b)-2*d**3)*v+d**3*(2*x+2*b-d)).mean()/24
            ts=sum((a**m)*X[m-1]-(b**m)*Y[m-1] for m in range(1,7))
            err=max(err,abs(np.mean(G(x+a)**2-g*g)/2-sum((a**m)*X[m-1] for m in range(1,7))))
            err=max(err,abs(t+.0005*ts-H(x+a,u+b)+H(x,u)))
    assert err<1e-10
    print('polynomial and direct acceptance maximum discrepancy',err)
    for s in (0,.035,.1,.34):
        for a in (.0001,.005,.3):
            D=lambda v:ndtr(ndtri(v)+s)
            c=a/(1-np.exp(-2.74))
            upper=2.74*D(c)
            for m in (c,c/2,.8):
                assert D(m)*min(2.74,-np.log1p(-min(.999999,a/m)))<=upper+1e-13
            v=minimize_scalar(lambda v:D(v)*np.log1p(-a/v),bounds=(c,1),method='bounded')
            assert v.success and -v.fun<=upper+1e-13
    print('rejection transfer check passed')
    check()
if __name__=='__main__':preflight()
