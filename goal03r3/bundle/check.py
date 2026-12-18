"""Scalar and finite-state checks on the folded density argument. No sampling."""
import sys
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy.integrate import quad
import folded as f
def finite():
    # Positive rational weights, identical marginals, crossed signs.
    law=[(F(1,2),F(1,3),F(1,5)),(F(1,2),F(5,3),F(9,5))]
    pair=[(F(4,5),F(2),F(1,4)),(F(1,5),F(1,4),F(2))]
    # Symmetrize the two innovations. The common factor cancels in supermodularity.
    pair=[(p/2,x*F(8,9),y*F(8,9)) for p,a,b in pair for x,y in ((a,b),(b,a))]
    assert sum(p*a for p,a,b in pair)==sum(p*b for p,a,b in pair)==1
    for i in range(81):
        k=F(i,20)
        G=lambda a,b:sum(p*max(F(0),(a*x+b*y)/2-k) for p,x,y in pair)
        for _,a,b in law:
            assert 2*G(a,b)<=G(a,a)+G(b,b)
    print('exact finite call pairing, 81 strikes')
def gaussian():
    def value(x,k):
        return max(0,x*(np.log(x)-k-1)+np.exp(k)) if x>np.exp(k) else 0.
    margin=1.
    for k in (.545,1.02,1.4,2.02):
        for l in (.069,.085,.1):
            v=np.sqrt(2*l)
            for y in (1,1.5,2.2,3.,4.,7.,20.,70.):
                t=np.exp(k+l)/y
                u=np.arccosh(max(1,t))/v
                g=lambda z:2*np.exp(-z*z/2)/np.sqrt(2*np.pi)*value(y*np.cosh(v*z)*np.exp(-l),k)
                exact=quad(g,u,13,epsabs=1e-14,epsrel=2e-14)[0]
                high=float(f.node(F(y),F(k),F(l)))
                assert high>=exact-1e-11
                if exact>1e-5:margin=min(margin,high-exact)
    print('folded Gaussian independent quadrature, minimum non-tiny margin',margin)
def chord():
    # Concave maximization on a chord, checked against a finer independent grid.
    x,y=F(1,2),F(13,10)
    beta=F(1,10)
    for c in range(1,10):
        w=F(c,10)
        g=lambda t:t*t/32-beta*(t-w)**2
        a,b=g(x),g(y)
        q=beta*(y-x)**2
        h=b-a+q
        top=max(a,b,a+h*h/(4*q) if 0<h<2*q else a)
        assert all(g(x+(y-x)*j/256)<=top for j in range(257))
    print('exact chord maximization')
if __name__=='__main__':
    finite()
    chord()
    gaussian()
