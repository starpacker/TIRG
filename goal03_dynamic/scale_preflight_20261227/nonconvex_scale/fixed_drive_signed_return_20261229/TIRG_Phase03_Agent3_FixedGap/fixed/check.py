"""Internal identities and scalar bounds only, no M1 trajectories or gate decisions."""
from fractions import Fraction as Q
from math import log,exp,pi,sqrt,erfc
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr

assert (Q(1,4)*Q(24,49)*Q(1,2))**-1 < 17
assert Q(16,15)*log(31)<4
assert Q(14,15)*log(15)/(log(15)+log(31/15))>0.5
assert 2*exp(4)+8<120
for f in (-1.,-.7,.0,.2,.9,1.):
    def integrand(x):
        return pi*pi*np.sin(pi*x)**2/(1-f*np.cos(pi*x))
    val,err=quad(integrand,0.,1.)
    assert abs(val-pi*pi/(1+sqrt(1-f*f)))<1e-10
print("PASS scalar constants and transport action")
def j(x):
    return 2*x*np.arctanh(x)
rng=np.random.default_rng(23011)
for n in (1,7,17):
    for case in range(5):
        u,l1,l2=rng.uniform(-.995,.995,(3,5000,n))
        if case>0:
            l1=1-10**rng.uniform(-9,-1,(5000,n))
            if case<3:
                l2=1-10**rng.uniform(-9,-1,(5000,n))
            else:
                l2=-1+10**rng.uniform(-9,-1,(5000,n))
            if case%2==0:
                u*=.1
        u,l1,l2=map(np.longdouble,(u,l1,l2))
        a=(1+u)/2
        w=a*l1+(1-a)*l2
        v=a*l1-(1-a)*l2
        q=a*l1*l1+(1-a)*l2*l2
        L=a*j(l1)+(1-a)*j(l2)
        np.testing.assert_allclose(q-v*v,(w-u*v)**2/(1-u*u),atol=1e-12)
        assert np.min(L-j(v))>-1e-8
        assert np.max(np.sqrt(j(w))-abs(u)*np.sqrt(j(v))-np.sqrt(np.maximum(0.,L-j(v))))<1e-6
        avg=lambda x:x.mean(1)
        assert np.max(j(avg(w))-17*(avg(u*u)*avg(j(v))+avg(L-j(v))))<1e-8
        assert np.max(avg(w)**2-2*(avg(u*u)*avg(v*v)+avg(q-v*v)))<1e-10
print("PASS 75000 conditional posterior checks, including near-saturated inputs")

# One-dimensional reflection of an equal-weight binary latent signal.
def solve(t):
    def coeffs(y):
        p=exp(-(y-1)**2/(2*t))/sqrt(2*pi*t)
        q=exp(-(y+1)**2/(2*t))/sqrt(2*pi*t)
        return (p+q)/2,np.tanh(y/t)
    H=quad(lambda y:coeffs(y)[0]*coeffs(y)[1]**2,-24,24,epsabs=1e-12)[0]
    loss=quad(lambda y:coeffs(y)[0]*(1-coeffs(y)[1]**2)**2/t,-24,24,epsabs=1e-12)[0]
    return H,loss
h=1e-5
H,loss=solve(1.)
assert abs((solve(1.+h)[0]-solve(1.-h)[0])/(2*h)+loss)<1e-7
assert abs(quad(lambda x:solve(1/x)[1]/x if x>.2 else
                quad(lambda z:exp(-z*z/2)/sqrt(2*pi)*(1-np.tanh(x+sqrt(x)*z)**2)**2,
                     -12,12)[0],0,1,points=[.2])[0]-H)<1e-6
I=2.
for mesh in (.5,.25,.125):
    grid=np.arange(-6,6+mesh/2,mesh)
    p=np.diff(ndtr(grid-1))
    q=p[::-1]
    Hb=np.sum((p-q)**2/(2*(p+q)))
    Ib=np.sum(p*np.log(p/q))
    assert 0 < H-Hb < mesh**2
    assert 0 < I-Ib < mesh**2
print("PASS Gaussian variance derivative, gain integral, quantization errors")
