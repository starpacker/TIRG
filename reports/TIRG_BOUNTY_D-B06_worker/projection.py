"""Exact conditional Wick tensor and chi-square dual"""
from fractions import Fraction as Q
from math import isqrt, prod
from itertools import product
def floor(a,p=13):
    return Q((a*10**p)//1,10**p)
def ceil(a,p=13):
    return -floor(-a,p)
def r(a):
    return Q(isqrt(a*10**44//1),10**22)
def u(a):
    return r(a)+Q(1,10**22)
def interval(a,b):
    assert a<=b
    def show(z):
        v=int(z*10**13)
        return str(v//10**13)+'.'+str(v%10**13).zfill(13)
    print(show(floor(a))+' .. '+show(ceil(b)))
def modes(R):
    return [k for k in product(range(-R,R+1), repeat=3) if sum(x*x for x in k)<=R*R]
ball=modes(3)
assert len(ball)==123
m=Q('2.974')
def K(i):return 9*sum(x*x for x in i)
q={i:m+K(i) for i in ball}
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
leg=[(1,0,0),(1,1,0),(2,1,0)]
shift=Q('.824')
linear=m-1-(shift**2+sum(1/x for x in q.values()))/2
from math import factorial as fac,comb
from collections import Counter,defaultdict
from functools import lru_cache
def up(x,n=14):
    k=-(-x*10**n//1)
    return str(k//10**n)+'.'+str(k%10**n).zfill(n)
def neg(a):return tuple(-x for x in a)
vis=leg+list(map(neg,leg))
@lru_cache(None)
def norm(w):
    return prod(Q(fac(t),1)/q[u]**t for u,t in Counter(w).items())
def fibers(k):
    f=defaultdict(lambda:defaultdict(Q))
    def add(w,z):
        f[tuple(sorted(i for i in w if i not in vis))][tuple(sorted(i for i in w if i in vis))]+=z
    add((k,),linear)
    for i in ball:
        rem=sub(k,i)
        if rem in q:add((i,rem),Q(K(i)+K(rem)-K(k),100)-shift/2)
        for j in ball:
            m=sub(rem,j)
            if m in q:add((i,j,m),Q(-1,6))
    return f
@lru_cache(None)
def wprod(x,y):
    # :x: times conjugate of :y: contracted only across the two lists
    out=[((),Q(1))]
    l,r=Counter(x),Counter(y)
    for i in vis:
        new=[]
        for c in range(min(l[i],r[i])+1):
            p=comb(l[i],c)*comb(r[i],c)*fac(c)/q[i]**c
            for w,m in out:new.append((tuple(sorted(w+(i,)*(l[i]-c)+(neg(i),)*(r[i]-c))),m*p))
        out=new
    return out
def dot(x,y):
    z=defaultdict(Q)
    for h in x.keys()&y.keys():
        for i,a1 in x[h].items():
            for j,a2 in y[h].items():
                for u1,v in wprod(i,j):z[u1]+=norm(h)*a1*a2*v
    return z
def power(o):
    return sum(norm(x)*y*y for x,y in o.items())
fs={i:fibers(i) for i in vis}
E=sum(power(f[()]) for f in fs.values())
C={(i,j):dot(fs[i],fs[j]) for i in vis for j in vis}
diag=[C[i,i][()] for i in vis]
assert all(C[i,j].get((),0)==0 for i in vis for j in vis if i!=j)
L=max(diag)
M=sum(diag)
B=sum(power(o)-o.get((),0)**2 for o in C.values())
print('E|d|^2, E|D|^2, lambda, HS fluctuation upper',*[up(z) for z in (E,M,L,B)])
assert Q('.1850620426313')<M/2<Q('.1850620426314')
s=Q('.4251917227372341')
M4=4*Q('.104950900288398600')
T=Q('.016')
Ehist=Q('.055244271243036070')
rate=sum(q[i] for i in leg)
def bound(t):
    assert 2*t>=M and t>2*L
    return t*s**2+2*E+B/(t-2*L)+(M4-M*M)/(4*t)
cost,t=min((bound(Q(i,1000)),Q(i,1000)) for i in range(200,2001))
pu=cost*(1/rate+T/2)+T/2*Ehist
print('t, projected cost, p^2, p, pJ upper',t,up(cost),up(pu),up(u(pu)),up(u(pu*Q('.000065023893498'))))
assert cost<Q('.28963831646238') and pu<Q('.00633828905071')
assert u(pu)<Q('.07961337231082') and u(pu*Q('.000065023893498'))<Q('.00064198148898')
assert Ehist==Q('.055244271243036070') and rate==Q('80.922')
print('PASS upper endpoint propagation, inherited density and positive-history premises.')
