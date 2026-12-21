"""Labeled expansion at an input word, without compressed generator tables."""
from counts import *
from fractions import Fraction as F
from itertools import combinations
from math import factorial as fac,prod
from functools import lru_cache
E=[sum(a*a for a in x)for x in V]
Q=[F('2.974')+9*k for k in E]
bias=F('.02')*sum(9*k/q for k,q in zip(E,Q))-F('.824')*(1+sum(1/q for q in Q)/2)-F('.824')**3/6
linear=F('1.974')-(F('.824')**2+sum(1/q for q in Q))/2
Z=idx[(0,0,0)]
assert Z==61
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def sub(a,b):return add(a,neg(b))
def orbit(H):return {bytes(sorted(H.translate(g)))for g in G}
@lru_cache(maxsize=50000)
def least(H):return min(orbit(H))
def toword(T):return bytes(idx[x]for x in T)
def mass(H):
    return prod(fac(t)for t in Counter(H).values())/prod(Q[i]for i in H)/len(orbit(H))
def kernel(p,L):
    if not L:return bias
    if len(L)==1:return linear
    if len(L)==2:return -F(103,250)-F(9,50)*sum(a*b for a,b in zip(V[L[0]],V[L[1]]))
    return -F(1,6)
@lru_cache(maxsize=4096)
def free(m,d):
    if d==0:return (b'',)if m==(0,0,0)else ()
    if d==1:return (bytes((idx[m],)),)if m in idx else ()
    return tuple(bytes((i,))+h for i,t in enumerate(V)for h in free(sub(m,t),d-1))
def column(H,nmax,slots=None):
    out=Counter()
    for j in slots if slots is not None else range(len(H)):
        p=H[j]
        out[least(H)]-=Q[p]
        rest=H[:j]+H[j+1:]
        for d in range(4):
            for m in range(min(d,len(rest))+1):
                r=d-m
                if len(rest)-m+r>nmax:continue
                for S in combinations(range(len(rest)),m):
                    J=bytes(122-rest[i]for i in S)
                    B=bytes(t for i,t in enumerate(rest)if i not in S)
                    delta=V[p]
                    for i in J:delta=sub(delta,V[i])
                    pref=F(fac(d),fac(r))/prod(Q[i]for i in J)
                    for A in free(delta,r):
                        w=least(bytes(sorted(B+A)))
                        out[w]+=pref*kernel(p,A+J)
    return {h:t for h,t in out.items()if t}
a=(1,0,0);c=(1,2,0);d=(-1,-1,0);b=(0,1,0)
Q4=toword([a,c,d,d])
def intrinsic():
    cols=[column(Q4,6,[j])for j in range(4)]
    M=column(Q4,6)
    assert cols[2]==cols[3]
    assert all(sum(T.get(h,0)for T in cols)==M.get(h,0)for h in set(M).union(*cols))
    for j in range(3):
        F0=Q[Q4[j]]/sum(Q[i]for i in Q4)
        yield {h:10**6*(cols[j].get(h,0)-F0*M.get(h,0))for h in set(M).union(cols[j])}
def low_words(n,cut=8):
    S=set()
    def rec(H,m,rem):
        if sum(abs(i)for i in m)>rem or len(H)>n:return
        if m==(0,0,0):S.add(least(H+bytes([Z])*(n-len(H))))
        if rem<1:return
        for i in range(H[-1]if H else 0,len(V)):
            if 0<E[i]<=rem:rec(H+bytes([i]),add(m,V[i]),rem-E[i])
    rec(b'',(0,0,0),cut)
    return sorted(S)
def high_columns(H):
    # Every input orbit that can raise into one fixed oriented H.
    cols=set()
    for j in (2,3):
        if len(H)-j+1>6:continue
        for I in combinations(range(len(H)),j):
            y=tuple(sum(V[H[i]][u]for i in I)for u in range(3))
            if y in idx:
                cols.add(least(bytes(x for i,x in enumerate(H)if i not in I)+bytes([idx[y]])))
    out={}
    for C in cols:
        images=orbit(C)
        z=F()
        for A in images:
            for i,p in enumerate(A):
                R=Counter(H)
                R.subtract(A[:i]+A[i+1:])
                if min(R.values())<0:continue
                birth=bytes(R.elements())
                assert len(birth)in (2,3)
                assert tuple(sum(V[b][u]for b in birth)for u in range(3))==V[p]
                z+=kernel(p,birth)*fac(len(birth))/prod(fac(t)for t in R.values())
        if z:out[C]=z/len(images)
    return out
def extra(n):
    steps=[(3,0,0),(0,3,0),(0,0,3)]
    L=[Q4+toword([a,neg(a)]),Q4+toword([b,neg(b)]),toword([a,c,d,d,a,neg(a)]),
       toword([(3,0,0),(-3,0,0)]*3),toword(steps+list(map(neg,steps))),
       toword([(2,1,-2),(-1,-2,1),(-1,1,1)]*2),
       toword([(2,2,1),(1,-2,2),(-3,0,0),(1,0,-2),(-1,0,-1)])]
    def make():
        for H in L:
            yield H+bytes([Z])*(n-len(H))
            if len(H)+2==n:yield H+toword([(3,0,0),(-3,0,0)])
            if len(H)==6:
                i=H[0];p,q=next(iter(free(V[i],2)))
                yield H[1:]+bytes([p,q])+bytes([Z])*(n-7)
                if n==8:yield H[1:]+next(iter(free(V[i],3)))
    return sorted({least(h)for h in make()})
if __name__=='__main__':
    for n in (7,8):print(n,len(low_words(n)),len(extra(n)))
