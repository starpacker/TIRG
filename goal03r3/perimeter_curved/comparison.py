"""Closed-form audit of the nonlinear radius and an independent tail check."""
from fractions import Fraction as F
from mpmath import iv
from functools import lru_cache
import radius, tails
from pathlib import Path
import sys
sys.path.insert(0,str(radius.root/'clock'))
import normal
assert Path(normal.__file__).resolve()==radius.root/'clock/normal.py'
R=iv.mpf
@lru_cache(None)
def integral(x):
    v=R(x.numerator)/x.denominator
    c=iv.sqrt(R(44)/775)
    return v-15*iv.atan2(v*c,1)/iv.sqrt(44*775)
def arcs():
    iv.dps=53
    h=radius.distance()
    n=m=0
    spare=99
    for j in range(1,49):
        t=F(j,8)
        for k in (F('4.503773'),F('4.34355'),F('4.160033')):
            x=radius.lift(k,t)
            assert integral(x)-integral(k)<R(j)/8
            n+=1
        for i in range(1,97):
            x=F(i,8)
            r=max(F(0),x-t)
            c=radius.S
            a=int(x*c);b=int(r*c)
            y=max(0,b-int(h[a]-h[b])//10**6)
            z=F(y,c)
            assert integral(x)-integral(z)<R(j)/8
            spare=min(spare,float((R(j)/8-integral(x)+integral(z)).a))
            m+=1
    print('inverse arcs, forward arcs, minimum forward slack',n,m,spare)
def cdf():
    iv.dps=90
    for j in range(-700,701):
        z=F(j,50)
        a,b=tails.bounds(z)
        check=normal.cdf(j*normal.step//50)
        assert R(a)/tails.P<check<R(b)/tails.P
    print('independent normal interval intersections',1401)
def transport():
    # Two-point regression scale with two mass assignments. For each log-likelihood
    # threshold its exact ROC point is below every admissible upper bound.
    mu=[F('1.06'),F('1.67')]
    for p in (F(1,10),F(1,10000)):
        cost=tails.price([(mu[0],p),(mu[1],F(0))])
        for theta in (1,3,5,7,9):
            def shifted(sign):
                return sum(a*radius.T.qfun(theta/m+sign*m/2)[1] for a,m in zip((1-p,p),mu))
            price=cost(shifted(1))
            assert shifted(-1)<price
    print('likelihood tails checked against analytic Gaussian shift, ten points')
if __name__=='__main__':
    assert __debug__
    arcs();cdf();transport()
