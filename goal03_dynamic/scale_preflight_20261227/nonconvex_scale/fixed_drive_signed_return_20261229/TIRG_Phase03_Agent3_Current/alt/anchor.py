"""Static sign for the six-window increment test."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations,product
from math import isqrt
a,b,c,e,z=(1,0,0),(-1,-1,0),(1,2,0),(0,1,0),(2,2,0)
def K(v):return 9*sum(x*x for x in v)
def AA(v):return 1+K(v)
def m(v):return Q(3,2)+AA(v)
def neg(v):return tuple(-x for x in v)
def root(x):
    r=isqrt(x.numerator*10**20//x.denominator)+1
    return Q(r,10**10)
def orb(o):
    return [tuple(s*x for s,x in zip(u,v)) for u in product([-1,1],repeat=3) for v in permutations(o)]
def CC(i,j,k):
    r=K(i)+K(j)+K(k)
    return sum(m(w)*(r-2*K(w)) for w in (i,j,k))/(r+Q(15,2))-42
modes=[p for p in product(range(-3,4),repeat=3) if K(p)<=81]
trips=[(a,e,54,Q(1,2)),(b,z,36,Q(1))]
# d_i d_b p = alpha X_-k. Current row derived exactly from the gradient formula.
for i,k,w,f in trips:
    h=CC(i,b,k)
    print('trial coefficient',i,k,h)
    assert h<0
U=Q(3396,1000)
pup=sum(w*CC(i,b,k)/(AA(k)+(U/2 if w>0 else 0)) for i,k,w,f in trips)
print('trial total upper',float(pup))
t=Counter()
for i,k,x,r in trips:
    for l,m1,v,h in [(i,b,k,x*r),(b,i,k,x*(1-r))]:
        if not h:continue
        for i1,b1,k1 in zip(orb(l),orb(m1),orb(v)):t[(i1,b1,k1)]+=h/48
term1=sum(Q(AA(i),AA(k))*x*x for (i,l,k),x in t.items())
term2=sum(t.get((k,l,i),0)*x for (i,l,k),x in t.items())
cZ=U+root(2*sum(Q(1,AA(i)**2) for i in modes))
term3=cZ/2*sum(sum(abs(x)*root(Q(1,AA(k))) for (i,l,k),x in t.items() if l==j)**2 for j in set(l for (i,l,k) in t))
print('three squared row terms',*map(float,(term1,term2,term3)))
fee=root(term1+term2+term3)
# Previous weighted Hodge residual E shifted has L4 gamma < 10.35.
# gamma E^2 = rank2 + rank4 + shifted mean squared
M=sum(1/m(i) for i in modes)
mean=Q(1355009543440023828182546961,3599661170105000000000000000)+(M/2-Q(3,2))*sum(-2*K(i)/(2*m(i)+m((0,0,0)))/m(i) for i in modes)
EE=Q(55967,10000)-Q(24836,100000)+mean**2
assert Q(18227,1000)**4<Q(1035,100)**4*Q(9665,1000)
er=root(EE+root(Q(9441,100000))*Q(1035,100)**2)
print('mean, row, gradient residual',float(mean),float(fee),float(er))
print('hessian fee',float(er*fee))
raw=pup+fee*er+Q(15594,2000)
print('static upper',float(4*raw))
assert 4*raw < -Q(2867,10)
