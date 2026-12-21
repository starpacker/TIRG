"""Exact whole-space Lyapunov inequalities for the original stationary law."""
import sympy as sp
from math import comb,lcm
from pathlib import Path
from fractions import Fraction as F
import json
from collections import Counter

here=Path(__file__).resolve().parent
assert __debug__
x,r=sp.symbols('x r')
Q=sp.Rational
# p: (delta, generator multiplier, coefficients for U^3 and U^4)
prices={
    6:('.145','.79',46,205),
    7:('.13','1.10',0,3000),
    8:('.13','1.27',0,52000),
    9:('.13','1.46',0,960000),
    10:('.13','1.60',0,19000000),
    11:('.13','1.76',0,390000000),
    12:('.13','1.9',0,8600000000)
}

def build(p,slot):
    d,c,A,B=map(Q,prices[p])
    t=2*x-1
    V=(1-t*t)/Q('.115')
    z=t+Q('.824')*r
    m=t+3*d*z
    P=t*t+d*V
    kpart=slot*((-1+Q('.01215'))*d*r*r+(Q('.02')*t-Q('.005')*m)*r)
    H=2*((1+122*d)*r**4-t*z*r*r-t*z**3/6
         +(-d*r**2-z*(t+d*z)/2+m**2/(24*d)+kpart)*V-d*V**2/6)
    # Normalized by U^p. Sympy works over QQ.
    poly=lambda z:sp.Poly(z,x,r,domain='QQ')
    loss=poly(P)**(p-3)*poly(P*H+4*(p-2)*(t*t+d*d*V)*r**4)
    return poly(A*r**(2*p-6)+B*r**(2*p-8)-1)-loss*(c*(p-1))


def table(f):
    # Map r=s/(4(1-s)); after clearing (1-s)^n the r powers
    # are already the Bernstein functions apart from normalization.
    m,n=f.degree(x),f.degree(r)
    den,c=f.clear_denoms(convert=True)
    common=lcm(*(comb(m,i) for i in range(m+1)))
    unit=lcm(*(4**i*comb(n,i) for i in range(n+1)))
    z=[[0]*(n+1) for i in range(m+1)]
    for (a,b),v in c.terms():
        k=int(v)*(common//comb(m,a))*(unit//(4**b*comb(n,b)))
        for j in range(a,m+1):
            z[j][b]+=comb(j,a)*k
    return z


def halves(A):
    n=len(A)-1
    L,R=[],[]
    for i in range(n+1):
        L.append([v<<(n-i) for v in A[0]])
        R.append([v<<(n-i) for v in A[-1]])
        A=[[u+v for u,v in zip(a,b)] for a,b in zip(A,A[1:])]
    return L,R[::-1]


def prove(A,d=0,co=0,cr=0):
    if all(min(row)>=0 for row in A):
        return Counter({d:1})
    if d==34 or min(A[0][0],A[-1][0],A[0][-1],A[-1][-1])<0:
        raise AssertionError((d,co*2**-((d+1)//2),cr*2**-(d//2)))
    if d%2:
        return sum((prove(list(zip(*z)),d+1,co,2*cr+k)
                    for k,z in enumerate(halves(list(zip(*A))))),Counter())
    return sum((prove(z,d+1,2*co+k,cr) for k,z in enumerate(halves(A))),Counter())


def run():
    stats=json.loads((here.parent/'six_defect/static.json').read_bytes())
    a,b=F('7.81'),F('58.343')
    assert F(stats['U'][3])<a and F(stats['U'][4])<b
    result={}
    for p,(d,c,A,B) in prices.items():
        parts={}
        for k in (9,81):
            t=build(p,k)
            leaves=prove(table(t))
            parts[str(k)]=[sum(leaves.values()),max(leaves)]
        val=F(A)*a+F(B)*b
        result[str(p)]=dict(delta=d,multiplier=c,cubic=A,quartic=B,
                leaves_depth=parts,upper=str(val),decimal=str(int(val*1000)//1000)+'.'+str(int(val*1000)%1000).zfill(3))
    return result


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
