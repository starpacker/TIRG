"""Posterior check via binary channels and a Gaussian channel with a shared offset."""
from itertools import product
import numpy as np
from scipy.special import xlogy
from scipy.integrate import quad
from math import exp,log,cosh,sqrt,tanh,pi
from balance import validate
def phi(a):return (xlogy(1-a,1-a)+xlogy(1+a,1+a))/2
def test(j):
    b,d,c=validate(j)
    b,d,c=float(b),float(d),float(c.mid)
    ell=1/(exp(1.37)-1)
    def gap(h,x,y):
        t=(1+h)/2
        r=t*x+(1-t)*y
        a=ell*np.cosh(np.minimum(1.74,np.arctanh(np.minimum(.99999,abs(r)))))
        D=1-(np.sqrt(1+2*ell+a*a)-a)*np.sqrt(np.maximum(0,1-r*r))
        g=lambda x:np.minimum(2*x*np.arctanh(np.clip(x,-.99999,.99999)),c*phi(x))
        return d*D+b*(phi(h)+t*phi(x)+(1-t)*phi(y)-phi(r))-t*g(x)-(1-t)*g(y)
    # Enumerate rational posterior cells, with endpoints, independent of the curvature grid.
    z=np.arange(-40,41)/40
    y=gap(z[:,None,None],z[None,:,None],z[None,None,:])
    assert y.min()>-2e-14
    x0=tanh(j/200)
    assert min(float(gap(*v)) for v in product((0,.001,-.001,-.1,.5),(x0,1),(-1,-x0,-.01,0,.01,x0)))>0
    # S,T independent. Y|S,T is N(T*(alpha+S*beta),1). Direction reversal negates Y.
    for alpha,beta in ((.5,.7),(0,1.1),(1.,0),(.3,1.5)):
        u,v=alpha+beta,alpha-beta
        def g(z):
            w1=exp(-u*u/2)*cosh(z*u)
            w2=exp(-v*v/2)*cosh(z*v)
            w=exp(-z*z/2)*(w1+w2)/sqrt(2*pi)
            h=(w1-w2)/(w1+w2)
            return w*gap(h,tanh(u*z),tanh(v*z))
        g0,e=quad(g,0,12,points=[j/(200*abs(k)) for k in (u,v) if abs(k)>0],epsabs=1e-7,limit=200)
        assert g0>e
        print(j,'alpha beta, mean price slack and numerical integration diagnostic',alpha,beta,g0,e)
if __name__=='__main__':
    for j in (280,285,290):test(j)
