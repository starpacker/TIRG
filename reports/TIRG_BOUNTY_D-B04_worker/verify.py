"""Exact arithmetic checks for the D-B04 partial certificate. No physical paths."""
from fractions import Fraction as F
from math import isqrt
from itertools import product
g2=F(3,2500)
loss=9*g2/16
d=F(1,18)-loss
z0=F(87,4)
z=F(109,5)
assert F(419,100)+z0-d*z0*z0 < -F(1,50)
assert 2*d*z0 > 1
assert F(4,3)*F(355,113) < F(419,100)
print("quadratic dissipation",d,"drift at 21.75",F(419,100)+z0-d*z0*z0)
sqrt3up=F(17321,10000)
sqrt2lo=F(14142,10000)
assert sqrt3up**2 > 3 and sqrt2lo**2 < 2
delta=z/(z+8)
margin=sqrt2lo*(1-delta*(1+sqrt3up)/2)
assert margin>F(9,10000)
print("self-contained normalized lower margin",margin)
other=sqrt2lo*(1-delta/2)-F(195074,100000)*delta/2
assert other>F(18,100)
print("using external orbit F certificate",other)
print("2 u_R g_R^2",2*g2/3)
assert 2*g2/3==F(1,1250)
# x/R direction u, |x|/R >= .999, p/R within .01 of .2 u.
# P_B retained on .69-.71, later product support within .9.
assert F(999,1000)-F(21,100) > F(67,100)
assert F(81,100) < F(85,100)
assert F(71,100)+F(21,100) < 1
assert 9*F(59,100)**2-1>2
# Exhaustive finite mask checks. Coordinates z outside ball enumerate a thin layer.
orbit=[a for a in product((-3,0,3),repeat=3) if sum(t*t for t in a)==18]
assert len(orbit)==12
for R in (9,19,37):
    tr=nn=rows=0
    G=R+5
    for a,b,c in product(range(-G,G+1),repeat=3):
        n0=a*a+b*b+c*c
        if not R*R < n0 <= G*G: continue
        n=t=0
        for r in orbit:
            u=(a*r[0]+b*r[1]+c*r[2])//3
            if n0+6*u+18>R*R: continue
            n+=1
            sign=int(n0+4*u+8<=R*R)-int(n0+2*u+2<=R*R)
            assert sign in (0,1)
            t+=sign
        assert 0<=t<=n<=6
        tr+=t
        nn+=n
        rows+=int(t>0)
    assert tr%12==0 and nn%12==0
    print("R",R,"trace",tr,"outside membership",nn,"nonzero matrices",rows)
print("PASS exact checks only; active signed residual remains open")
