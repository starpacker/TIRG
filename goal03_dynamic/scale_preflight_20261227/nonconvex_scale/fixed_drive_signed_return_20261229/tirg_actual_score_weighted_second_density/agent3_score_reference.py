"""Rational Gaussian moment bounds for the *true* score estimates. Python 3.10+."""
from math import comb,factorial
from itertools import product
from collections import Counter
from fractions import Fraction as F
def dot(a,b):return 9*sum(i*j for i,j in zip(a,b))
modes={v for v in product(range(-3,4),repeat=3) if dot(v,v)<=81}
rho=F(9665,1000)
score=F(17614,1000)
def rootup(v,p):
    assert v>=0
    k=10**7
    a,b=0,k
    while b**p<v*k**p:b*=2
    while a+1<b:
        c=(a+b)//2
        if c**p>=v*k**p:b=c
        else:a=c
    return F(b,k)
def moments(k,m):
    zero=not any(k)
    mat={}
    for i in modes:
        row={}
        for s in ([1] if zero else [1,-1]):
            j=tuple(x+s*y for x,y in zip(i,k))
            if j in modes:
                row[j]=F(dot(i,j)-21,2*dot(i,i)+5)*(2 if zero else 1)
        mat[i]=row
    tr=[F(0)]*(2*m+1)
    for i in modes:
        p={i:F(1)}
        for n in range(1,2*m+1):
            q={}
            for a,v in p.items():
                for b,w in mat[a].items():q[b]=q.get(b,0)+v*w
            tr[n]+=q.get(i,0)
            p=q
    cum=[F(0)]+[2**(i-1)*factorial(i-1)*tr[i] for i in range(1,2*m+1)]
    if zero:cum[1]-=42
    mom=[F(1)]
    for i in range(2*m):
        mom.append(sum(comb(i,j)*cum[j+1]*mom[i-j] for j in range(i+1)))
    return [mom[2*n]*(1 if zero else F(4**n,comb(2*n,n))) for n in range(m+1)]
M=10
orbits=Counter(tuple(sorted(map(abs,v))) for v in modes)
table={k:moments(k,M) for k in orbits}
def norm(m,w):
    ans=0
    for k,c in orbits.items():
        den=dot(k,k)+2+9*sum(k) if w else 1
        ans+=rootup(rho*table[k][m],m)*F(c,den)
    return rootup(ans,2)
def interp(U,m):
    return rootup(score**(m-2)*U**2,m)
u=F(500)
for n in range(5):
    upper=min(rootup(score**4+2*(interp(u,m)*norm(m,0))**2,4) for m in range(2,M+1))
    assert upper<u
    u=upper
print("L4 score bound",u)
for m in range(2,M+1):
    b=interp(u,m)*norm(m,1)
    print('m =',m,'weighted V <=',float(norm(m,1)),'second density <=',-(-b*100//1)/100)
assert score**4+2*500**2*norm(2,0)**2<500**4

assert u<F(10661,100)
assert interp(u,5)*norm(5,1)<2246

