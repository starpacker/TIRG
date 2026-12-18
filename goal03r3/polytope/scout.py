"""Continuous four-posterior design. Uncertified."""
import numpy as np
from scipy.optimize import differential_evolution as opt
from scipy.special import xlogy
def phi(v):return .5*(xlogy(1-v,1-v)+xlogy(1+v,1+v))
def trial(c,b):
    l=1/np.expm1(1.37)
    v=l*np.cosh(1.74)
    w=np.sqrt(1+2*l+v*v)-v
    def obj(a):
        h,x,y=a
        r=(.5+h/2)*x+(.5-h/2)*y
        z=(l+1)
        u=(1+2*l)*r*r
        D=np.where(abs(r)<np.tanh(1.74),u/(z+np.sqrt(z*z-u)),1-w*np.sqrt(np.maximum(0,1-r*r)))
        def g(q):return np.maximum(b*phi(q)-2*q*np.arctanh(np.clip(q,-.9999999999,.9999999999)),(b-c)*phi(q))
        f=phi(r)*b-b*phi(h)-(.5+h/2)*g(x)-(.5-h/2)*g(y)
        return -f/np.maximum(1e-10,D)
    xm=.999999999999
    best=min([opt(obj,[(-.45,.45),(0,xm),bounds],seed=17,vectorized=True,updating='deferred',tol=1e-9) for bounds in [(-xm,0),(0,.3),(.8,xm)]],key=lambda x:x.fun)
    return -best.fun,best.x
if __name__=='__main__':
    for u in [1.3,1.4,1.5]:
        x=np.tanh(u)
        c=2*x*u/phi(x)
        for j in (0,.001,.005,.01,.02,.03,.04,.05,.06,.08,.1,.15):
            b=c+j
            d,v=trial(c,b)
            print(*np.round([c,b,d,(c*.799-d)*1027-(b-c)*983,*v],8),flush=True)
