"""Tensor contractions using signed axis orbits. Complete kernel indices are incoming momenta."""


from moments_ou import *
from collections import Counter
from functools import cache
from math import prod
import numpy as np
from itertools import combinations,permutations
def graphs(deg):
    d=deg[0]
    if len(deg)==2:
        if deg[0]==deg[1]:
            yield (d,)
        return
    for e in opts(deg[1:],d):
        for g in graphs(tuple(x-y for x,y in zip(deg[1:],e))):yield e+g
@cache
def opts(deg,d):
    if not deg:return ((),)if not d else ()
    return tuple((k,)+g for k in range(min(deg[0],d)+1)for g in opts(deg[1:],d-k))
def pair(s):
    if not s:yield ();return
    for j,v in enumerate(s[1:]):
        for rest in pair(s[1:1+j]+s[j+2:]):yield ((s[0],v),)+rest
def topology(deg):
    n=len(deg)
    pairlist=tuple((i,j)for i in range(n)for j in range(i+1,n))
    perms=[p for p in permutations(range(n))if tuple(deg[i]for i in p)==deg]
    axes=[tuple(pairlist.index(tuple(sorted((p[i],p[j]))))for i,j in pairlist)for p in perms]
    out=set()
    for g in graphs(deg):
        if g in out:continue
        family={tuple(g[i]for i in p)for p in axes}
        out.update(family)
        yield g,len(family)
def build(deg,edges):
    V=[[]for _ in deg]
    for (i,j),h in zip(combinations(range(len(deg)),2),edges):
        for l in range(h):V[i].append((i,j,l));V[j].append((i,j,l))
    return [(('W',len(x)),tuple(x))for x in V]
def arrange(A,B):
    x,I=A;y,J=B
    cross=tuple(a for a in I if a in J)
    u=tuple(a for a in I if a not in J)
    v=tuple(a for a in J if a not in I)
    p=tuple(map(I.index,u+cross));q=tuple(map(J.index,cross+v))
    return (x,p,y,q,len(cross)),u+v
def choice(G):
    v=None
    for i,j in permutations(range(len(G)),2):
        if len(G[i][1])>len(G[j][1]):continue
        (x,p,y,q,r),K=arrange(G[i],G[j])
        if not r or len(K)>4:continue
        z=(len(K),len(p),len(repr(x)),len(repr(y)),i,j)
        if v is None or z<v:v=z
    return v[-2:]if v else None
def all_graph(d):
    for j in range(d+1):
        deg=(2,)*(d-j)+(4,)*j
        for e,w in topology(deg):
            yield deg,e,w*comb(d,j)*prod(factorial(k) for k in deg)//prod(factorial(k)for k in e)
