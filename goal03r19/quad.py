"""Deterministic Gauss-Legendre residual for both integrated expressions."""
from fractions import Fraction as Q
from math import prod,factorial,isqrt
from itertools import product
def error(n,x,tri=False):
    # Affine exponents nonpositive at either endpoint, slope <= x
    return Q(factorial(n)**4,(2*n+1)*factorial(2*n)**3)*x**(2*n)*(2+4*n/x if tri else 1)
def run():
    rates=[2+9*sum(i*i for i in a) for a in product(range(-3,4),repeat=3) if sum(i*i for i in a)<=9]
    v,s,a,b=map(Q,['3.55','19.1','.302','.708'])
    assert len(rates)==123
    assert sum(1/Q(r) for r in rates)<v
    assert sum(isqrt(10**20//r)+1 for r in rates)<10**10*s
    assert 11*a*a>1 and 2*b*b>1
    # all Fourier l1 coefficient envelopes, each field weighted by gamma sigma
    R=Q('3.5')*b+v*s/6+Q('1.62')*v
    J=R+v*b
    G=(Q('3.5')+v+s*s/2+Q('3.24')*s)*R
    # d1 and d2 contact coefficients. C effective coefficient norm <=2/q.
    C=Q(4,13)
    t=Q('1.08')
    H=2*(G*a+J*R)+C*(t+s)*R
    Z=Q('1.23')*(a*a*G+a*H)
    e=error(9,Q('2.736'),True)+error(6,Q('.752'))
    charge=e*Z**2*prod(range(1,14,2))
    print('R,J,G,H,Z,e,cost',*(float(x) for x in (R,J,G,H,Z,e,charge)))
    assert charge<Q('.00001')
    T=Q('1.23')*(a*a*J+a*(2*J*a+C*(t*a+v/2)))
    # L²(Gaussian) then bridge at 0, then the stopped likelihood
    p=error(9,Q('1.368'))*T*31*Q('1.875')*Q('1.18')
    print('one norm price',float(p))
    assert p<Q('1e-17')
if __name__=='__main__': run()
