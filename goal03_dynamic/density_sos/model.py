"""Linear constraints of cubic and quartic Gram decompositions."""
from itertools import product,combinations_with_replacement,permutations
from collections import Counter,defaultdict
from functools import cache
from math import prod
import numpy as np
def K(x):return 9*sum(j*j for j in x)
ball=[v for v in product(range(-3,4),repeat=3) if K(v)<=81]
def neg(x):return tuple(-j for j in x)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def canon(x):return tuple(sorted(map(abs,x)))
orient=list(product((-1,1),repeat=3))
group=list(product(permutations(range(3)),orient))
def act(p,g):
    a,s=g
    return tuple(p[j]*b for j,b in zip(a,s))
@cache
def orbit(x):return len({act(x,g) for g in group})
@cache
def moves(x):
    return np.array([ball.index(act(x,g)) for g in group],dtype=np.int32)
@cache
def label(w):
    a=np.stack([moves(x) for x in w])
    a.sort(axis=0)
    return int(((128**np.arange(len(w),dtype=np.int64))@a).min())
def key(w):return len(w),label(tuple(sorted(w)))
def setup():
    pairs=defaultdict(list)
    for i,j in combinations_with_replacement(ball,2):
        k=add(i,j)
        if k==canon(k) and (K(i)+K(j)>0):pairs[k].append((i,j))
    keys={};cols=[];sizes=[]
    for idx,k in enumerate(sorted(pairs)):
        n=len(pairs[k]);c=0<K(k)<=81
        sizes.append(n+c)
        for a,(i,j) in enumerate(pairs[k]):
            d=1+(i!=j)
            for r,(u,v) in enumerate(pairs[k][:a+1]):
                w=key((i,j,neg(u),neg(v)))
                b=(1+(r!=a))*orbit(k)*d*(1+(u!=v))
                cols.append((idx,a,r,keys.setdefault(w,len(keys)),b,K(k),False,orbit(k)*(1+(r!=a))))
            if c:
                w=key((i,j,neg(k)))
                b=orbit(k)*K(k)*d
                v=(K(i)+K(j)-K(k))//2
                cols.append((idx,a,n,keys.setdefault(w,len(keys)),b,v,True,orbit(k)*2))
    return pairs,sizes,cols,keys
if __name__=='__main__':
    P,s,c,k=setup()
    print(len(P),s,sum(s),len(c),len(k),sum(t[-2]for t in c))
