"""Deterministic Fock-sector pilot, no physical samples."""
from collections import Counter,defaultdict
from itertools import product
from functools import cache
from math import factorial as fac,comb,prod,sqrt
import sys,json
from pathlib import Path
here=Path(__file__).resolve().parent
m=2.974
beta=.824
O=(0,0,0)
K={k:9*sum(v*v for v in k)for k in product(range(-3,4),repeat=3)if sum(v*v for v in k)<=9 and k!=O}
S=sum(1/(k+m)for k in K.values())+1/m
e0=sum(k/(k+m)for k in K.values())/50-beta*(1+S/2)-beta**3/6
e1=m-1-(S+beta**2)/2
def neg(x):return tuple(-v for v in x)
def sub(x,y):return tuple(u-v for u,v in zip(x,y))
def rep(v):return tuple(sorted(map(abs,v)))
def orb(v):return 6*2**sum(i>0 for i in v)//prod(fac(j)for j in Counter(v).values())
def fall(n,r):return fac(n)//fac(n-r)
@cache
def groups(n,p):
    if not n:return {():1} if p==O else {}
    if n==1:return {(K[p],):1} if p in K else {}
    a=Counter()
    for y,k in K.items():
        for H,b in groups(n-1,rep(sub(p,y))).items():a[tuple(sorted(H+(k,)))]+=b
    return dict(a)
@cache
def labels(u):
    if u==0:return [O]
    if u==1:return sorted({rep(p)for p in K})
    return sorted({rep(sub(p,q))for p in K for q in K})
@cache
def spectator(n,p):
    if n==0:return 0 if p==O else None
    if n==1:return K.get(p)
    if sum(a*a for a in p)>9*n*n:return None
    z=max(n,sum(n*t*t+r*(2*t+1) for t,r in (divmod(v,n)for v in p)))
    return 9*(z+(sum(p)-z)%2)
@cache
def kernel(r,t,z):
    result=defaultdict(list)
    for a in (0,1):
        c=r-a
        l=t+c
        e=1-a
        if c<0:continue
        for u in range(4-l):
            j=l+u
            for b in range(u+1):
                if b+e>z:continue
                zz=z-e+u-2*b
                v=comb(u,b)*comb(j,u)*comb(l,c)*sqrt(fall(z,e+b)*fall(zz,u-b))*m**((e-u)/2)
                result[zz].append((a,j,v))
    return dict(result)
@cache
def block(r,t,z):
    d=defaultdict(lambda:defaultdict(float))
    for p in labels(min(r,t)):
        for X,n in groups(r,p).items():
            for Y,k in groups(t,p).items():
                P=sum(X)+sum(Y)
                s=sum(X)+r*m
                for zz,rows in kernel(r,t,z).items():
                    y=0.
                    for a,j,v in rows:
                        def atom(i):return (e0,e1,(P-2*i)/100-beta/2,-1/6)[j]
                        if a:y+=v*sum((m+i)*atom(i)for i in X)/r
                        else:y+=v*atom(0)
                    d[zz,p][s]+=n*k*y*y/prod(i+m for i in X+Y)
    return {key:tuple(y.items()) for key,y in d.items()}
@cache
def row(n,z):
    data=defaultdict(float)
    for r in range(min(n,4)+1):
        for t in range(5-r):
            F=Counter()
            for (zz,p),word in block(r,t,z).items():
                E=spectator(n-r,p)
                if E is None:continue
                rate=(n-r+z)*m+E
                F[zz]=max(F[zz],sum(b/(s+rate)**2 for s,b in word))
            y=n-r+t
            for zz,alpha in F.items():data[y,zz]+=sqrt(fall(n,r)*fall(y,t)*alpha)
    return dict(data)
def run(N=14):
    import numpy as np
    from scipy.optimize import linprog
    ix=[(n,z)for k in range(1,N+1)for z in range(k+1) for n in [k-z]if n!=1]
    allidx=ix+[(n,z)for k in range(N+1,N+3)for z in range(k+1)for n in [k-z]if n!=1]
    A=np.zeros((len(ix),len(allidx)))
    b=np.zeros(len(ix))
    price=np.array([min(1.046968,sqrt(154.965/(m*(n+z)+spectator(n,O))),sqrt(11.073/(n*36/11.974)))if n else 1.046968 for n,z in allidx])
    for j,(n,z) in enumerate(ix):
        A[j,j]=1
        for (i,k),x in row(n,z).items():
            if i==1:continue
            if i+k==0:b[j]+=x
            else:A[j,allidx.index((i,k))]-=x
    h=linprog(-np.ones(len(allidx)),A,b,bounds=np.column_stack([np.zeros(len(price)),price]),method='highs')
    assert h.success
    for n in range(2,11):
        print(n,' '.join('%.5f'%h.x[allidx.index((n,i))] for i in range(4)if n+i<=N), 'sum',round(sum(row(n,0).values()),3),{k:round(v,3)for k,v in row(n,0).items()if v>.001})
if __name__=='__main__':run()
