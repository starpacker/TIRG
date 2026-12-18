"""Mixed powers of distinct legs via gradient residuals and charge comparison."""
from noise import R,iv,sqrt,q,C,P,J
from charged import K,I,add,sub
from functools import lru_cache
from itertools import product
from collections import defaultdict
from fractions import Fraction as F
from math import isqrt
iv.dps=44
grid=10**15
def ceil(x,y):return (x+y-1)//y
@lru_cache(None)
def covariance():
    pair=defaultdict(int)
    for i,j in product(K,repeat=2):pair[add(i,j)]+=ceil(grid,K[i]*K[j])
    d={i:grid for i in K}
    for _ in range(8):
        high=sum(ceil(d[i],K[i]) for i in K)
        low=sum(2*grid**2//(2*t*grid+high) for t in K.values())
        new={}
        for i,t in K.items():
            z=sum(ceil(d[j]*pair[sub(i,j)],grid*K[j]) for j in K)
            v=2*t*grid+low
            new[i]=min(d[i],ceil(2*t*grid**2,v)+ceil(2*t*grid**2*z,3*v**2))
        d=new
    high=sum(ceil(d[i],K[i]) for i in K)
    low=sum(2*grid**2//(2*t*grid+high) for t in K.values())
    assert high<336944*10**10
    return {i:R(t)/grid for i,t in d.items()},R([low,high])/grid
M,beta=covariance()
def neg(k):return tuple(-i for i in k)
@lru_cache(None)
def var(r):
    return (2*sum(M[j]/(K[j]*K[sub(r,j)]) for j in K if sub(r,j) in K)).b
def joint(j,k):
    if j==k or j==neg(k):return 2*M[j]
    # all static products here have first leg nonzero; handle k=0
    # and collinear k by the general even spectral bound.
    return ((M[j]+M[k])/2).b

@lru_cache(None)
def applied(j,r):
    # y_j (Y_r - E Y_r) is odd; its derivative has mean only at p=r+j.
    out=var(r)
    out+=4*sum(joint(j,k)/(K[k]*K[sub(r,k)]) for k in K if sub(r,k) in K)
    k=sub(r,j)
    if k in K:
        out+=4*sqrt(var(r)*joint(j,k)/(K[j]*K[k]))
    if add(r,j) in K:
        out+=8*M[j]**2/(K[add(r,j)]*K[j])
    return (out/3).b
@lru_cache(None)
def residual(j):
    a=1+beta/(2*K[j])
    u=(2*a*a*M[j]-2*a).b
    assert u>0
    v=sum(applied(j,sub(p,j))/(K[p]*K[j]) for p in K)
    short=sum(applied(j,sub(p,j))/(K[p]*K[j]) for p in [j,neg(j)])
    x=(u+v+2*sqrt(u*short))/8
    return x.b

def upper(j,k,m):
    # Test any lower bound m on E |y_j y_k|^2; all bounds are monotone in m.
    d=(M[j]+M[k])/2
    s=sqrt(R(K[j]*K[k]))
    corr=R(0)
    for r in (add(j,k),sub(j,k)):
        v=var(r)-4*d/(K[j]*K[k])
        assert v>0
        corr+=2*m/s-sqrt((d-m)*v)
    corr/=4*s
    a=1+beta/(2*K[j])
    b=1+beta/(2*K[k])
    return (M[j]*M[k]+(sqrt(residual(j)*residual(k))-corr)/(a*b)).b

@lru_cache(None)
def bound(i):
    j,k=I[i-1],I[(i+1)%3]
    # These representatives may need a simultaneous rotation: the three
    # listed vectors obey I[0]+I[1]==I[2].
    lo=0
    hi=10**7
    while hi-lo>1:
        m=(hi+lo)//2
        t=R(m)/10**7
        if t>((M[j]+M[k])/2).b or upper(j,k,t)<t:hi=m
        else:lo=m
    return min((R(hi)/10**7/(K[j]*K[k])).b,P.pair2(i-1,(i+1)%3).b)
if __name__=='__main__':
    print('marginals',*[float(M[j].b) for j in I],beta)
    for i,j in enumerate(I):
        x,y=i-1,(i+1)%3
        print('leg, residual, old and new normalized pair',i,float(residual(j)),float((P.pair2(x,y)*q[x]*q[y]).b),float((bound(i)*q[x]*q[y]).b))
