"""Exact checks of both signs in the mixed ODE and Green formula."""
from fractions import Fraction as Q
from functools import lru_cache
from collections import defaultdict
from math import prod

# Polynomials in two real OU coordinates. Covariance [[a,b],[b,c]]
# solves [[-1,1],[-2,-4]] S + S [[-1,-2],[1,-4]] = -2 I.
a,b,c=Q(23,30),Q(-7,30),Q(11,30)
assert a-b==1 and -2*a-5*b+c==0 and 2*b+4*c==1
@lru_cache(None)
def moment(n,m):
    if min(n,m)<0:return 0
    if n:return (n-1)*a*moment(n-2,m)+m*b*moment(n-1,m-1)
    if m:return (m-1)*c*moment(0,m-2)
    return 1
def mean(p):return sum(x*moment(*k)for k,x in p.items())
def add(*ps):
    out=defaultdict(Q)
    for p in ps:
        for k,v in p.items():out[k]+=v
    return {k:v for k,v in out.items() if v}
def mul(p,q):
    if isinstance(p,(int,Q)):return {k:p*v for k,v in q.items()}
    return add(*({(i+k,j+l):v*w}for (i,j),v in p.items()for(k,l),w in q.items()))
def D(p,t):
    return {(i-(t==0),j-(t==1)):v*(i,j)[t]for(i,j),v in p.items()if(i,j)[t]}
def d(p):return [D(p,t)for t in range(2)]
x={(1,0):1};y={(0,1):1}
B=[add(mul(-1,x),y),add(mul(-2,x),mul(-4,y))]
det=a*c-b*b
J=[add(B[0],mul(c/det,x),mul(-b/det,y)),add(B[1],mul(-b/det,x),mul(a/det,y))]
def dot(p,q):return add(*(mul(u,v)for u,v in zip(p,q)))
def L(p):return add(D(D(p,0),0),D(D(p,1),1),dot(B,d(p)))
def Q2(p,r):return add(L(L(p)),mul(-r*r,p))
def R(p,r):return add(L(Q2(p,r)),mul(11,Q2(p,r)))
def S(p,q):
    u,v=d(p),d(q)
    h=4*mean(dot([dot(J,d(m))for m in u],v))
    o=6*mean(add(mul(u[0],v[1]),mul(-1,mul(u[1],v[0]))))
    assert mean(add(mul(p,L(L(q))),mul(-1,mul(q,L(L(p))))))==h+o
    return h,o
def full(p):return Q2(R(p,9),7)
f={(3,1):2,(1,1):1};g={(2,0):1,(0,2):3,(0,0):-1}
u,v=f,g
for n in range(15):
    y1,y2=S(f,R(v,9)),S(g,R(u,7))
    l=mean(mul(f,full(v)))-mean(mul(g,full(u)))
    r=mean(mul(Q2(f,7),R(v,9)))-mean(mul(Q2(g,9),R(u,7)))
    r+=sum(y1)-sum(y2)
    assert l==r
    if n==0:assert y1[0] and y1[1] and l
    u,v=L(u),L(v)
print("PASS mixed ODE on OU polynomial space, 15 derivatives")

# Exact five-node inversion on f(t)=prod_{i=0}^4(exp(-t)-2^(-i)).
# h=log 2, rates distinct integers outside the support 0,...,5.
def lin(p,k):return [(p[i-1] if i else 0)-(k*p[i] if i<len(p)else 0) for i in range(len(p)+1)]
w=(7,9,-7,-9,11)
z=Q(1,2)
f=[1]
for k in range(5):f=lin(f,z**k)
e={}
for a in w:
    p=[1]
    for b in w:
        if b!=a:p=lin(p,z**b)
    e[a]=[t/prod(z**a-z**b for b in w if b!=a)for t in p]
def integral(k,i):
    return sum((z**(i*k)-z**(a*k))/(a-i)/prod(b-a for b in w if a!=b)for a in w)
for j in (1,2):
    weights=[sum(a**j*e[a][k] for a in w)for k in range(5)]
    def integ(i):return sum(weights[k]*integral(k,i)for k in range(1,5))
    assert integ(0)==sum(weights)/prod(w)>0
    assert sum(x*prod(a-i for a in w)*integ(i)for i,x in enumerate(f))==-sum(x*i**j for i,x in enumerate(f))
print("PASS both Green kernels on exact rational nodes")
