"""Independent nodal proof, threshold, actual lag contrast, noise and continuous range."""
from itertools import permutations
from math import factorial, prod, isqrt
from fractions import Fraction as Q
from functools import lru_cache
import sys

h=Q(1,250)
rates=(Q('47.5'), Q('52.5'), -50, 100, 140, 155)
slope=Q('.018475')
curv=Q('2.837')
def sqrtup(x):
    return Q(1+isqrt(int(x*10**36)),10**18)
def det(a):
    lo=hi=0
    for p in permutations(range(6)):
        sign=(-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
        t=u=sign
        for i,j in enumerate(p):
            x,y=a[i][j]
            combos=(x*t,x*u,y*t,y*u)
            t,u=min(combos),max(combos)
        lo+=t
        hi+=u
    return lo,hi
def scaled(x):
    y=x*10**55
    return y//1,-(-y//1)
def exp(x):
    assert abs(x)<3
    y=sum(x**j/factorial(j) for j in range(76))
    r=2*x**76/factorial(76)
    return scaled(y-r)[0],scaled(y+r)[1]
def solve():
    a=[[exp(-i*w*h) for i in range(5)]+[scaled(w)] for w in rates]
    den=det(a)
    assert prod(den)>0
    bounds=[]
    for j in range(6):
        b=[r[:j]+[scaled(w*w)]+r[j+1:] for r,w in zip(a,rates)]
        vals=[Q(x,y) for x in det(b) for y in den]
        bounds.append((min(vals),max(vals)))
    return bounds
def short(x):
    return float(x)
weights=solve()
C=weights[-1][0]
ab=sum(max(map(abs,r)) for r in weights[1:5])
times=[h*i for i in range(5)]
# Coefficient of the integral kernel follows by applying the functional to 1,t,t².
P=prod(rates)
assert P<0
m0,m1=[-sum(r[i] for r in weights[:5])/P for i in [0,1]]
e1=sum(Q(1,r) for r in rates)
e2=e1**2-sum(Q(1,r*r) for r in rates)
assert m0>0 and e1>0 and e2>0
l1=(weights[5][1]-sum(x*w[0] for x,w in zip(times,weights)))/P-e1*m1
u1=(C-sum(x*w[1] for x,w in zip(times,weights)))/P-e1*m0
u2=(2-sum(x*x*w[1] for x,w in zip(times,weights)))/P-2*e1*l1-e2*m0
assert l1>0 and u2/m0<Q('.006422')**2
print('contrast weights incl. constant then C',*[short(x) for x,y in weights])
print('kernel mass, mean t, rms t',short(m1),short(u1/m0),short(sqrtup(u2/m0)))
print('required sup under cancellation',int((C*slope-curv)/m1))
print('sum abs on observed lags',short(ab))
assert C>1200 and ab<1186500
def witness(cap):
    budget=C*slope-curv-m1*cap
    print('source cap',-(-cap//1),'contrast lower',short(budget),'max lag lower',short(budget/ab))
    return budget/ab
base=witness(463*10**9)
assert base>Q('6e-6')
# Reading variance in engineering coordinates. Deliberately allow twice the stated noise.
va=Q(2,23)+Q('.00150')
vb=Q(2,41)+Q('.00088')
vc=Q(2,95)+Q('.00045')
variance=Q('9.526')*sqrtup(96)*va*vb**2*vc
def kl(d):
    price=d*d/(2*variance)
    print('passive variance upper', short(variance),'KL/g^4 liminf lower',short(price))
    return price
kl(base)
assert variance<Q(".000437814")
assert (C*slope-curv)/m1>741800000000
assert all(lo*sign>0 and hi*sign>0 for (lo,hi),sign in zip(weights[1:5],[1,-1,1,-1]))
assert C*slope-curv-m1*379321000000>Q('9.45')
if '--source' not in sys.argv:
    d=witness(379321000000)
    assert d>Q("7.96e-6") and kl(d)>Q("7.24e-8")
if '--source' in sys.argv:
    import certificate as c
    from two import j2
    assert c.rates==rates and j2<2750
    c.j2=Q(2750)
    averaged=c.total(rates,Q('.006422'))
    print('time averaged source upper',short(averaged))
    d=witness(averaged)
    assert d>Q('7.96e-6') and averaged<379321*10**6
    assert kl(d)>Q('7.24e-8')
if '--range' in sys.argv:
    from hermite import data
    shifted=tuple(x+51 for x in rates)
    # data returns a lower bound for h*C, lower |K1| and upper h*|K2|.
    def cover(a,b,depth=0):
        c,k,_=data(shifted,a)
        m=data(shifted,b)[2]-c*k
        assert m>0 and max(shifted)*b<=1
        r=Q(463*10**9)*m/((c-102*b)*slope-b*curv)
        assert r>0
        if r<1:return 1,r
        assert depth<20
        d=(a+b)/2
        n,x=cover(a,d,depth+1)
        l,y=cover(d,b,depth+1)
        return n+l,max(x,y)
    n,u=cover(Q('.00170'),h)
    assert n==57 and u<Q('.99322')
    print('closed subintervals',n,'max ratio',short(u))
