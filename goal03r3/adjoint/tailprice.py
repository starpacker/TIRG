"""Deterministic price of changing only the likelihood before Gaussian IBP."""
from pathlib import Path
from fractions import Fraction as F
from math import comb,prod
from functools import lru_cache
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'clock'))
from calendar_bound import R,iv,cdf,seed,step,c18,rr
def lowerQ(x):
    j=int(float(x.a)*step)-2
    assert j/step<float(x.a)
    if j>=18*step:return cdf(18*step)
    if j<=-18*step:return R(1)
    return cdf(j)
@lru_cache(None)
def prob(d):
    if d<F('.27'):return R(1)
    return rr(c18.probability(d))
def norm_u(n):
    # bare linear and third Wiener chaos bounds
    b=R('.071')/iv.sqrt(R(6))
    a=R('.343')-3*b
    assert a>0 and n%2==0
    return sum(comb(n,j)*a**(n-j)*b**j*prod(range(1,n+2*j,2)) for j in range(n+1))**(R(1)/n)
def norm_w(n):
    return R('1.024')+norm_u(n)+norm_u(2*n)**2/2
def scoretail(p,s,stepcount=20):
    # S cutoff +/- s, dyadic current bound split
    total=0
    for i in range(14*stepcount):
        a,b=F(i,stepcount),F(i+1,stepcount)
        t=rr(b)/64
        v=iv.sqrt(2*t)
        c=iv.exp(p*(p-1)*t)*lowerQ((s-2*p*t)/v)+iv.exp(-p*s)*lowerQ(s/v)
        total+=c*prob(a)**(1-p/12)
    c1=total*(norm_w(12)*iv.exp(R(3)/12))**p
    assert 3*p*(p-1)<R(12) and 3*p<8
    c2=2*prob(F(14))**(R(2)/3)*iv.exp(1)*norm_w(8)**p
    return 2*(c1+c2)**(1/p)
def full4():
    # crude bound on true adjoint error, parity projections cost at most one
    return 3*iv.exp(R('.75'))*norm_w(4)
if __name__=='__main__':
    print('price4',full4())
    for k in [4,8,12,16,24]:print('u',k,norm_u(k))
    for p in [R('2'),R('2.2')]:
        for r in ['1.25','1.5','1.75','2.0']:
            print(p,r,scoretail(p,R(r)))
