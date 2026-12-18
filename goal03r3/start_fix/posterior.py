"""Deterministic posterior entropy interpolation for continuous Gibbs startup.
The linear program is optional. Only rational and interval verification matters.
"""
from pathlib import Path
from fractions import Fraction as F
from math import comb
from mpmath import iv
import sys,csv,runpy
here=Path(__file__).resolve().parent
repo=here.parents[1]
R=iv.mpf
def rr(x):return R(x.numerator)/x.denominator
def ceiling(x):
    u=F(str(float(x.b)+1e-15))
    assert rr(u)>x
    return u
def check():
    runpy.run_path(str(repo/'research196/curl.py'))
    runpy.run_path(str(repo/'research168/cubic.py'))
    # A endpoint moments checked by gate_fix/chain.py. Mean offset including
    # delta is within the 1/2 margin of the deterministic proof.
    assert F('.24')+4*F('.03')+F('.16')**3/F('.12')<F('.5')
    assert F('.195')**2/10**6>F('3.8e-8')
    assert F('.164')**2/10**6>F('2.683e-8')
def bernstein(p,n):
    return [sum(p[k]*F(comb(i,k),comb(n,k)) for k in range(min(i+1,len(p)))) for i in range(n+1)]
def subdivisions(v):
    a=[];b=[]
    while v:
        a.append(v[0]);b.append(v[-1])
        v=[(x+y)/2 for x,y in zip(v,v[1:])]
    return a,b[::-1]
def check_pos(p,d):
    if min(p)>=0:return True
    if d==0:return False
    return all(check_pos(v,d-1) for v in subdivisions(p))
def price(c,dc,m,s,b,guess,n=22):
    assert 0<=c<=F('.75') and b>0
    # f(z)/z = 1+4c(1-z)(3-5z)
    f=[1+12*c,-32*c,20*c]
    p=[m*v for v in f]+[F(0)]*3
    p[1]+=dc
    for i,x in enumerate(f):
        for j,y in enumerate(f):p[i+j+1]+=s*s*x*y/(4*b)
    # numerator divided by z and -log(1-z)/z denominator.
    v=bernstein(p,n)
    h=bernstein([F(1,i+1) for i in range(n+1)],n)
    for e in (1,3,7,15,30,60,120,250,500,1000,3000,10000):
        g=guess*(1+F(e,1000))
        if check_pos([g*x-y for x,y in zip(h,v)],7):return g
    raise ValueError('check interpolation')
def certify():
    iv.dps=48
    c,b,l=zip(*[tuple(map(F,row)) for row in csv.reader((here/'parameters.csv').open())])
    n=len(c)
    assert n==64
    c=c+(F(0),)
    def a(j):return R('2.28')*(1-iv.exp(-R('.00268')*j))/R('2.68')
    J=D=R(0)
    C=R(0)
    for i in range(n):
        y=a(i+1)
        assert y<R('.16')
        r=a(i)/R('.16')
        m=ceiling(R('.000466')-r*R('.000067'))
        s=ceiling(R('.000195')-r*R('.000031'))
        second=R('3.37')*y**4/16000
        J+=rr(m)+second-(R('.000261982') if i<48 else R(0))
        cross=R('.000005')*45*y*y*iv.sqrt(2*J)
        C+=cross
        cost=b[i]/100000
        g=max(price(u,c[i+1]-c[i],m,s,cost,l[i]/1000) for u in c[i:i+2])
        D+=rr(cost)+2*rr(g)*J+second+cross
        if (i+1)%16==0:print('step, J, D+penalty',i+1,J.b,D.b)
    print('total cross',C.b)
    print('affinity deficits A, B',(1-iv.exp(-D)).b,(1-iv.exp(-J)).b)
    assert D<R('.0008235158') and J<R('.01542974')
    return D.b,J.b
if __name__=='__main__':
    check()
    certify()
