"""Verify transfer against signed expansion in two exponentials. No draws."""
import sys
from pathlib import Path
from fractions import Fraction as F
from math import comb,factorial
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tangent_source'))
import power as p

def K(n,k,j):
    return sum((-1)**a*comb(k,a)*comb(n-k,j-a) for a in range(j+1))

def audit(n):
    m,tail=p.series(n)
    rate=comb(n,2)
    assert tail>=F((rate*p.B)**11,factorial(11))/(1-rate*p.B/12)
    for h,block in enumerate(m,1):
        for j,row in enumerate(block):
            count=0
            for k,rounded in enumerate(row):
                unscaled=F(sum(K(n,2*j,r)*K(n,r,2*k)*(((n-2*r)**2-n)//2)**h for r in range(n+1)),2**n)
                assert unscaled>=0
                count+=unscaled
                value=unscaled*p.B**h/factorial(h)
                assert 0 <= F(rounded,p.S)-value < F(1,p.S)
            assert count==rate**h

def histories():
    z,q,s=p.data()
    out=[]
    for i in range(16):
        out.append(z)
        z=p.step(z,p.better)
    return out,q,s

def rhs(X,r):
    # Upper dyadic grid in 112-bit units.
    n=X.numerator<< (112*r)
    a,b=0,1
    while b**r*X.denominator<n:b*=2
    while b-a>1:
        m=(a+b)//2
        if m**r*X.denominator<n:a=m
        else:b=m
    assert b**r*X.denominator>=n
    return F(b,1<<112)

def fmt(v):
    return f'{(-(-v.numerator*10**12//v.denominator))/10**12:.12f}'

def main():
    for n in p.LEVELS:audit(n)
    print('All 900 Taylor coefficients match signed binomial expansion and outward grid')
    z,q,s=histories()
    fourth=p.q4price(False)
    t=sum(sum(p.source(m,q,s,fourth)) for m in z)
    assert t<F('.000170487984810') and rhs(t,2)<F('.013057105')
    print('visible',t)
    print('i, O2, O4, O6, O8, O10')
    for i,m in enumerate(z):print(i,*[fmt(m[n][-1]) for n in p.LEVELS])
    print('Y, k, sum_i ||Y²||k, same average')
    for j in [0,-1]:
        for n in p.LEVELS:
            k=n//2
            u=sum(rhs(m[n][j],k) for m in z)
            print(('E','O')[j],k,fmt(u),fmt(u/16))
    g=rhs((F('.111555234')/32)**2+F('.000982446')**2,2)
    print('L2 gamma, moment 3/2',fmt(g),fmt(rhs(g**3,2)))
if __name__=='__main__':
    assert __debug__
    main()
