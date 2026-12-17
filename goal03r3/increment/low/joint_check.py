"""Numerical cross-checks of the analytic Gaussian formulas, no random samples."""
import numpy as np
from scipy.special import roots_laguerre
from scipy.integrate import quad
from math import exp, sqrt as root, pi
from secant import coefficient,c,h,q,nu,J,grid
from prefix_clock import R,lognormal

def coefficient_check():
    x,w=roots_laguerre(16)
    nodes=np.array(np.meshgrid(x,x,x)).reshape(3,-1)
    masses=np.prod(np.array(np.meshgrid(w,w,w)).reshape(3,-1),axis=0)
    worst=0.
    for noisy in (False,True):
        v=np.array([float(y.b) if noisy else 0. for y in nu])
        s=np.array([float(y.mid) for y in c])
        t=(1/np.array(q)+v)[:,None]*nodes
        sig2=8*float(h.mid)+4*v
        a=sum((2*s[i]-sum(s))**2*sig2[i]*t[(i+1)%3]*t[i-1] for i in J)
        for p in (12,16,20,24,28,32,36,48):
            exact=float(coefficient(p,noisy).b)
            num=(masses@a**(p//2))**(1/p)
            worst=max(worst,abs(num/exact-1))
    assert worst<3e-13
    print('joint Gaussian relative error',worst)

def clock_check():
    worst=0.
    for t in (.13,.24,.43,.85,2.24):
        for k in (0.,.5,1.,2.,3.):
            a=(k+t)/root(2*t)
            f=lambda x:(exp(root(2*t)*x-t)-exp(k))**2*exp(-x*x/2)/root(2*pi)
            exact=quad(f,a,30,epsabs=1e-23)[0]
            code=float(lognormal(R(str(t)),R(str(k))).b)
            worst=max(worst,code/exact-1)
            assert 1-1e-10<code/exact<1.001
    print('max lognormal outward excess ratio',worst)
    for x,y,u,v,z in grid:
        assert z>0 and R(z)/10**7 > R(str(float(y)/2))**R('.5')
    print('strictly positive score thresholds',len(grid))

if __name__=='__main__':
    coefficient_check()
    clock_check()

