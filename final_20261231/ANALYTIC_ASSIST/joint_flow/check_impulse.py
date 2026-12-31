"""Exact scalar enclosure for the positive impulse interval."""
from fractions import Fraction as F
from math import isqrt
from check_disk import ROWS

def upper_sqrt(x):
    n = 10**6
    return F(isqrt((x*n*n).__floor__())+1,n)

def check_impulse():
    if not all(F('.94') <= F(row[2]) <= F('1.02') for row in ROWS):
        raise ValueError('dual interval')
    if F('.441')**2 < 2*F('.0972'):
        raise ValueError('drift')
    t = F('.23')
    for i in range(23,160):
        r,s=F(i,100),F(i+1,100)
        L=max(F('.94'),min(F('1.02'),1/r))
        J=L/2-L*L*r/4
        d=F('8.86')+F('15.75')*s
        B=(upper_sqrt(d)/6+F('.441'))**2
        cost=B/2+s**3*t/(4*(1+s*t/2)**2)
        lower=F('.3459')-s*t/(2+s*t)-upper_sqrt(J*t*cost)
        if lower <= F('.008'):
            raise ValueError((i,lower))
    print('impulse T=.23, lower=.008, 137 rational cells PASS')

if __name__=='__main__':
    check_impulse()
