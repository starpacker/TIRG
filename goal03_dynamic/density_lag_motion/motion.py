from initbins import *
from itertools import product,permutations,combinations
from functools import cache
from math import factorial as fac, comb, prod, isqrt,ceil
from collections import Counter
def words(col):
    return old.marked(old.X if col=='F'else old.Y,-1)
def neg(H):return tuple(sorted(old.neg(k)for k in H))
def encode(k):return k[0]+64*k[1]+4096*k[2]
def mode(i):
    x=(i+32)%64-32;j=(i-x)//64
    y=(j+32)%64-32
    return x,y,(j-y)//64
def side(B):
    j=len(B)-1
    return [{k:F(y,10**25*fac(j)*comb(j,r)) for k,y in h.items()} for r,h in enumerate(B)]
def bins(W,grad=False):
    n=max(map(len,W))-int(grad)
    D={j:[Counter()for r in range(j+1)]for j in range(int(not grad),n+1)}
    for H,v in W.items():
        M=len(H)
        z=v**2*prod(fac(k)for k in Counter(H).values())/prod(old.q[x]for x in H)
        for i in range(M)if grad else [None]:
            a=ceil(z*(old.q[H[i]] if grad else 1)*10**25)
            T=[encode(k)for l,k in enumerate(H)if l!=i]
            for j,b in enumerate(D[len(T)]):
                for t in combinations(T,j):b[sum(t)]+=a
    return {j:side(B)for j,B in D.items()}
def mainbins(col):return bins(words(col))
def group():
    for p in permutations(range(3)):
        for s in product((-1,1),repeat=3):
            yield p,s
@cache
def rot(k,h):
    p,s=h
    a=mode(k)
    return encode(tuple(z*a[i]for z,i in zip(s,p)))
def mixed(X,Y,minimum=1):
    scale=10**35
    def to_int(b):
        return {j:[{p:ceil(scale*x) for p,x in y.items()}for y in v]for j,v in b.items()}
    mean=sum(F(0)+fac(i)*old.sq(X[i][0][0]*Y[i][0][0]) for i in X if i in Y)
    X,Y=to_int(X),to_int(Y)
    @cache
    def pair(V,i,W,j,r,h=None):
        a,b=(X if V==0 else Y)[i][r],(X if W==0 else Y)[j][r]
        return sum((v*b.get(-rot(k,h)if h else -k,0)for k,v in a.items()),0)
    H=[Counter()for _ in range(48)]
    mats=list(group())
    for a,b,c,d in product(X,Y,X,Y):
        if (a+b+c+d)%2:continue
        for l in range(min(a,b)+1):
            for w in range(min(a-l,c)+1):
                x=a-l-w
                u=(a+b+c+d)//2-d-a+x
                m=b-l-u
                v=c-w-u
                if min(x,u,m,v)<0:continue
                assert x+m+v==d
                rank=w+x+u+m
                if rank<minimum:continue
                num=fac(a)*fac(b)*fac(c)*fac(d)//(fac(l)*fac(w)*fac(x)*fac(u)*fac(m)*fac(v))
                C=pair(0,a,1,b,l)*pair(0,c,1,d,v)
                for j,h in enumerate(mats):
                    z=min(C,pair(0,a,0,c,w,h)*pair(1,b,1,d,m,h),pair(0,a,1,d,x,h)*pair(1,b,0,c,u,h))
                    H[j][rank]+=num*(isqrt(z)+1)
    A={i:F(sum(y[i]for y in H),48*scale**2) for i in range(1,max(X)+max(Y)+1)}
    return mean, A
if __name__=='__main__':
    d=json.loads(gzip.decompress((folder/'bins.gz').read_bytes()))
    for a,b in [('F','G'),('G','F')]:
        A=mainbins(a)
        B=unpack(d[b])
        m,v=mixed(A,B)
        print(a,'mean',float(m),'var',float(sum(v.values())),'sd',float(old.sigma*old.sq(sum(v.values()))),'per',*[round(float(x),5)for x in v.values()],flush=True)
