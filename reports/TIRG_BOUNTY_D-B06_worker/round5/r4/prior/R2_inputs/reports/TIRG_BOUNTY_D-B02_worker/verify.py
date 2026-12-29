"""Algebra only. No stochastic or physical simulation."""
from fractions import Fraction as Q
from math import isqrt

for x in range(-4, 5):
    for y in range(-4, 5):
        assert 2*(x*x+x*y+y*y) - x*x-y*y == (x+y)**2
        for z in range(-4, 5):
            assert x**3-(x-z)**3-3*y*y*z == 3*(x*x-y*y)*z-3*x*z*z+z**3
            assert x*x-(x-z)**2-2*y*z == 2*(x-y)*z-z*z
            assert x**3-y**3-3*y*y*(x-y) == (x+2*y)*(x-y)**2
print('PASS cubic and active remainders, line segment coercivity')

for C in [Q(1),Q(11,3),Q(10**6)]:
    for k in [Q(1,20), Q(1,10)]:
        a=k/(C+k)
        t=1/(2*(C+k))
        assert Q(1,2)+k*t == 1-C*t == (1+a)/2
        for g in (0, a/2, a*Q(99,100)):
            b=a
            count=0
            while b<1:
                c=min(1,2*b-g)
                assert c>b and c<=b+Q(1,2)
                assert min(2,Q(3,2)+b,1+2*b-g)==1+c
                assert 3-(1+c)==2-c
                assert (3-(2-c))/2==(1+c)/2
                b=c
                count+=1
                assert count<=64
print('PASS exponent balance and finite bootstrap samples, conditional on (7)')

for R in (64, 128, 256, 512, 1024):
    modes=set()
    pairs=[]
    for j in range(R//8, R//4+1, 4):
        for k in range(R//8, R//4+1):
            n=isqrt(R*R-j*j-k*k)-2
            pair=((j,k,n),(j+1,k,n))
            for v in pair:
                assert (R-4)**2 <= sum(t*t for t in v) <=R*R
                assert v not in modes
                modes.add(v)
            pairs.append(pair)
    for u,v in pairs:
        j,k,n=u
        assert (j-1,k,n) not in modes and (j+2,k,n) not in modes
    expected=Q(len(pairs),4*R)
    assert expected>=Q(R,1024)
    print('PASS analytic sign posterior R=%d pairs=%d E[m*M Sigma M m]=%s' %
          (R,len(pairs),expected))
print('Algebra and lattice examples only. No physical data. Gate D OPEN.')
