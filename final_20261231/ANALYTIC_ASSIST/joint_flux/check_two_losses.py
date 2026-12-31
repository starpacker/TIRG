"""Rational checks. No stochastic model integration."""
from fractions import Fraction as F
from itertools import product


def check(q, name):
    if not q:
        raise ArithmeticError(name)


for b,c,d in [('4.16','.509','.759'),('8.36','.654','.880')]:
    check(F(b)*(1-F(c))**2>1 and F(b)*(1-F(d))>1, 'limits')
count = 0
for k, m, n in product([F(0), F(3, 5), F(2, 3), F(5, 2)], repeat=3):
    # K rotates the 12-plane by k times a quarter turn, M=(1,m,n)
    mu = (m*m+n*n)/(1+m*m+n*n)
    delta = k*k/(1+k*k)
    if delta+mu >= 1:
        continue
    r = (1-k*m)/(1+k*k)
    norm = r**2+((m+k)/(1+k*k))**2+n**2
    basic = 1-mu-delta
    check(r>0 and norm>0 and r*r >= basic**2*norm, 'simple angle')
    # C_*^2 = basic+2u-2sqrt((basic+u)*u).
    t = mu*delta
    for a in (r*r/norm, r*r*(1-mu)/(1-delta)):
        y = basic+2*t-a
        check(y <= 0 or y*y<=4*t*(basic+t), 'angle')
        if n==0:
            check(y>=0 and y*y==4*t*(basic+t), 'simultaneous equality')
    # projection of Pe onto A=(-m, n, 0)
    s = 1-delta
    i = (m-k*n)*s
    check((i-m*s)**2==n*n*s*(1-s), 'score projection')
    count+=1
print(f'PASS: two-loss thresholds and {count} rational plane-rotation cases.')
