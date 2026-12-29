"""Exact graph sums, outward fixed-point Fourier coefficients, no sampling."""
from score_inputs import *
from math import prod
from functools import lru_cache
from collections import defaultdict
from itertools import permutations
o=(0,0,0)
D=10**9
def add(i,j):return (i[0]+j[0],i[1]+j[1],i[2]+j[2])
def sub(i,j):return (i[0]-j[0],i[1]-j[1],i[2]-j[2])
s={i:1/(dot(i,i)+F(5,2)) for i in modes}
t=sum(s.values())
d=t/2-F(3,2)
assert d>0
C=F(27,8)+t**2/8-3*t/4
assert 0<C<3
def powers(up):
    f={i:int(D*v)+up for i,v in s.items()}
    a=[{o:1},f]
    for _ in range(3):
        k=defaultdict(int)
        for x,v in a[-1].items():
            for y,w in f.items():k[add(x,y)]+=v*w
        a.append(dict(k))
    return a
def orb(x):return tuple(sorted(map(abs,x)))
def evaluate(up,degree):
    a=powers(up)
    @lru_cache(None)
    def block(e):
        # Orient on 01,02,03,12,13,23.  Solve Kirchhoff at 0,1,2.
        A,B,C,D0,E,G=[a[i] for i in e]
        cnt=Counter(orb(x) for x in A)
        r=0
        for x,nn in cnt.items():
            l=0
            row=[(z,v*E.get(sub(x,z),0)) for z,v in D0.items()]
            row=[(z,v) for z,v in row if v]
            for y,w in B.items():
                h=C.get(add(x,y),0)
                if h:l+=h*w*sum(v*G.get(add(y,z),0) for z,v in row)
            r+=nn*A[x]*l
        return F(r,D**sum(e))
    pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    perm=[[pairs.index(tuple(sorted((p[i],p[j]))))for i,j in pairs] for p in permutations(range(4))]
    ans=F(0)
    for e in product(range(5),repeat=6):
        deg=[sum(x for x,r in zip(e,pairs) if i in r) for i in range(4)]
        if any(v not in [2,4] for v in deg[:degree]) or any(deg[degree:]):continue
        def key(u):return (len(a[u[0]])*len(a[u[1]])*len(a[u[3]]),-u[0],u)
        h=min((tuple(e[i] for i in p) for p in perm),key=key)
        ans+=block(h)*d**deg.count(2)/prod(factorial(x)for x in e)
    return ans
m2=evaluate(1,2)
m3=evaluate(1,3)
l3=evaluate(0,3)
m4=evaluate(1,4)
print('second, third lower, upper, fourth upper', *map(float,[m2,l3,m3,m4]))
def expcap(x):
    assert 0<=x<12
    return sum(x**n/factorial(n) for n in range(60))+2*x**60/factorial(60)
def rate(a):
    H=(expcap(a*C)-sum((a*C)**n/factorial(n) for n in range(4)))/C**4
    return a*a*m2/2-a**3*l3/6+H*m4
Z=1+evaluate(0,2)/2-m3/6
assert Z>1
chi=(1+rate(2))/Z**2-1
print("Z lower, rho cap, chi square, rho^4", *map(float,[Z,expcap(C)/Z,chi,(1+rate(4))/Z**4]))

assert chi<F(9441,100000) and expcap(C)/Z<F(9526,1000) and (1+rate(4))/Z**4<F(11711,1000)
