"""Exact polynomial envelope for the ρ−1 transfer, Python 3.10+."""
from fractions import Fraction as F
from itertools import product
from math import factorial

modes=[k for k in product(range(-3,4),repeat=3) if sum(i*i for i in k)<=9 and any(k)]
s0=sum(F(2,5+18*sum(i*i for i in k))for k in modes)
a,b,c,d,e,f,g,h=coef=tuple(map(F,'2.840 -2.201 5.0411 -.16228 .11807 -1.19283 -.50558 .51069'.split()))
def mul(p,q):
    r=[0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):r[i+j]+=x*y
    return r
def combine(*terms):
    return [sum(x) for x in zip(*([k*x for x in p]for k,p in terms))]
def test(u,v,left=(0,1),right=(1,0),depth=0):
    assert depth<40
    N,D=zip(left,right)
    J=combine((1,N),(-s0,D))
    K=combine((1,N),(-9,D))
    H=combine((h,N),(v,D))
    A=e+v
    B=combine((d,D),(f,J),(2*v,K),(4*v,N))
    B=combine((1,mul(B,H)),(-(g+4*v)**2/4,mul(N,D)))
    C=combine((a-u,mul(D,D)),(b,mul(J,D)),(c,mul(J,J)),(v,mul(K,K)))
    if min(C)>=0 and (min(B)>=0 or min(combine((4*A,mul(C,mul(H,H))),(-1,mul(B,B))))>=0):
        return depth
    mid=tuple(x+y for x,y in zip(left,right))
    return max(test(u,v,left,mid,depth+1),test(u,v,mid,right,depth+1))
def top(i):
    E=sum(F(i,48)**j/factorial(j) for j in range(20))
    return max(0,F('9.526')/E-1)**2
assert top(80)<=1 and e>0 and h>0
worst=test(F(1),F(0))
for i in range(80):
    v=2*(top(i)-top(i+1))
    u=top(i)+v*i/2
    assert v>=0
    worst=max(worst,test(u,v))
print('maximum subdivision depth',worst)
# Endpoints supplied by weight.cpp with outward integer rounding,
# in the direction required by the eight coefficient signs.
terms=[16176,11181,14758,72733,431411,45252,16522,49042]
amount=sum(x*y for x,y in zip(coef,terms))
print('bound on density correction',float(amount)**.5)
assert amount<313**2
