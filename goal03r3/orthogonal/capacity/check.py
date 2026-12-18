"""Independent finite-state and Gaussian diagnostics for the mass inequalities."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path
import sys
from numpy.polynomial.hermite_e import hermegauss
import numpy as np
from scipy.special import ndtr
from scipy.integrate import quad
import mass
R=mass.R

def finite():
    n=0
    for v in product(range(5),repeat=4):
        for w in product(range(3),repeat=4):
            if sum(w)!=4:continue
            # Four equiprobable base atoms with total mass s=2.
            s=F(2)
            E=sum(v)/s
            T=sum(vv*vv for vv in v)/s
            keep=sum(q*vv*vv for q,vv in zip(w,v))*F(1,4)
            for d in (F(21,50),F(1,5),F(7,8)):
                left=1+(1/d-1)/s
                right=((1-d)*(s-1)+1/d-1)/s**2
                assert keep<=left*T-right*E**2
                n+=1
    print('rational cut checks',n)
    a=F(17,20)
    n=0
    for i,j,t in product(range(25),range(25),range(50)):
        lhs=F(max(0,(i-j)**2-t)+max(0,(i+j)**2-t),2)
        rhs=max(0,i*i-a*t)+j*j/(2*(1-a))
        assert lhs<=rhs
        n+=1
    print('rational positive-part sign checks',n)

def gaussian():
    # 5^6 rule integrates the degree-eight polynomial in 3 independent
    # complex standard Gaussians exactly before floating-point rounding.
    z,w=hermegauss(5)
    sel=np.indices((5,)*6).reshape(6,-1)
    u=(z[sel[::2]]+1j*z[sel[1::2]])/np.sqrt(2)
    weight=w[sel].prod(axis=0)/(2*np.pi)**3
    check=0.
    for g,b in (([1,2,3],[2-1j,-3j,1+1j]),([1j,2j,3j],[-2+1j,2,2j]),([0,1,0],[1,2j,2])):
        L=np.real(np.array(g)@u)
        Q=np.real(np.array(b)@(np.roll(u,1,axis=0)*np.roll(u,-1,axis=0)))
        e=lambda f:float(weight@f)
        x=e(L*L);y=e(Q*Q)
        assert abs(e(L**4)/(x*x)-3)<1e-12 and abs(e(Q**4)/(y*y)-6)<1e-12
        check=max(check,e(L*L*Q*Q)/(x*y))
    assert check<=3+1e-12
    print('Gaussian variance products, max mixed ratio',check)
    maxerr=0.
    for x,y in ((1.,.49),(2.,.55),(.32,1.),(.07,1.1)):
        ref=quad(lambda z:(x*z*z-y)*np.exp(-.5*z*z)*np.sqrt(2/np.pi),np.sqrt(y/x),np.inf)[0]
        test=float(mass.plus(R(str(x)),R(str(y))))
        maxerr=max(maxerr,abs(ref-test))
        assert ref<test+1e-12 and test<ref+1e-6
    print('quadrature versus outward price, largest gap',maxerr)
def dynamic():
    # Test the covariance costs where Loewner domination is least obvious.
    # Two-component L+Q, four mixtures of two Gaussian coordinates, and
    # acceptance chosen at the upper tail separately in each direction.
    z,w=hermegauss(182)
    i=np.indices((182,182)).reshape(2,-1)
    x,y=z[i]
    W=w[i].prod(axis=0)/(2*np.pi)
    S=np.array([.4,.8,1.2,1.5])
    T=np.array([.025,.05,.075,.1])
    r=.44
    m=np.array([4*r**3,6*r**2,4*r,1.])
    ell=np.vstack([x+2*y,2*x-y])
    quad0=np.vstack([x*y,(x*x-y*y)/2])
    M=np.concatenate([a*ell+b*quad0 for a,b in zip(S,T)],axis=1)
    W=np.concatenate([a*W for a in m])
    bound=0
    for angle in np.linspace(0,np.pi,27):
        v=np.array([np.cos(angle),np.sin(angle)])@M
        k=np.argsort(-v*v)
        select=W[k].cumsum()
        t=np.searchsorted(select,1.)
        best=W[k[:t]]@v[k[:t]]**2+(1-select[t-1])*v[k[t]]**2
        bound=max(bound,best)
    lim=.31*5*(m@S**2)
    upper=lim+sum(a*float(mass.plus(R(5*s*s),R(.85*lim))) for a,s in zip(m,S))+m@T**2/.3
    assert bound<upper
    print('adversarial truncation, PSD limit',bound,upper)
if __name__=='__main__':
    finite()
    gaussian()
    dynamic()
