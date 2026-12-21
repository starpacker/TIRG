"""Exact Gaussian shell-force energies and gradient Gram by four rooted Wick vertices."""
from collections import Counter,defaultdict
from functools import cache
from fractions import Fraction as F
from itertools import product,combinations,permutations
from math import prod,factorial,lcm
from pathlib import Path
import numpy as np
import json
assert __debug__
here=Path(__file__).resolve().parent
mom=list(k for k in product(range(-3,4),repeat=3) if sum(x*x for x in k)<=9)
enc=lambda k:k[0]+31*k[1]+31**2*k[2]
T={enc(k):9*sum(x*x for x in k) for k in mom}
M=F('2.974')
beta=F('.824')
q={k:v+M for k,v in T.items()}
den=lcm(*(x.numerator for x in q.values()))
V=Counter({k:int(den/x) for k,x in q.items()})
assert all(V[k]*x==den for k,x in q.items())
lin=2-beta**2/2-sum(V.values())*F(1,2*den)
E=list(combinations(range(4),2))
cross=[(i//2!=j//2) for i,j in E]
K0=[9,18,45]
def mag(k):return tuple(sorted(map(abs,k)))
reps={mag(k):enc(k) for k in mom}
def counts(k):return Counter(mag(p) for p in mom if T[enc(p)]==k)
@cache
def shell(K):return [k for k in T if T[k]==K]
def trans(w,h):
    b=Counter()
    for (i,j),n in zip(E,w):
        b[tuple(sorted((h[i],h[j])))]+=n
    return tuple(b[e] for e in E)
perms=[v for v in permutations(range(4)) if v[0]//2==v[1]//2]
def degrees(w):return tuple(sum(n for e,n in zip(E,w) if k in e) for k in range(4))
def diagrams():
    tab=Counter()
    for w in product(range(4),repeat=6):
        d=degrees(w)
        if not min(d) or max(d)>3:continue
        if not sum(t for t,c in zip(w,cross) if c):continue
        t=min(trans(w,h) for h in perms)
        tab[t]+=prod(map(factorial,d))//prod(map(factorial,w))
    assert len(perms)==8
    return tab
pair=Counter()
for a,b in product(T,T):pair[a+b]+=V[a]*V[b]
double0=Counter({a:2*V[0]*V[a] for a in T})
@cache
def first(K):
    i=shell(K)[0]
    two=sum(V[p]*V[i-p]*(10*(T[p]+T[i-p]-K)-412)**2 for p in T if i-p in T)
    three=sum(V[p]*pair[i-p] for p in T)
    return [lin**2*V[i]/den,F(2*two,den**2*10**6),F(three,6*den**3)]

def tensor6(K,w):
    # F^2, six edges. All kernels -1/6. Two distinct edges per vertex
    # after merging multiple lines, except for the complete graph.
    i,j,k,l,m,n=w
    assert i==n and j==m and k==l
    s=shell(K)
    if max(w)==3:return None
    if min(w):
        d=Counter({a:sum(V[i-a] for i in s) for a in pair})
        v=z=0
        for u,count in Counter(map(mag,mom)).items():
            p=reps[u]
            t=count*V[p]*sum(V[r]*V[b]*V[-p-r-b]*d[p+r]*d[p+b] for r,b in product(T,T))
            v+=t
            if p==0:z+=4*t
    else:
        # Cycle. Starting at A, walk along edges with nonzero multiplicity.
        v=z=0
        walk=next(t for t in permutations(range(4)) if t[0]==0 and all(
          w[E.index(tuple(sorted(e)))] for e in zip(t,t[1:]+t[:1])))
        edges=[E.index(tuple(sorted(e))) for e in zip(walk,walk[1:]+walk[:1])]
        assert len(edges)==4 and {w[i] for i in edges}=={1,2}
        for a,b in product(s,s):
            rates=(a,-a,b,-b)
            for p in (V if w[edges[-1]]==1 else pair):
                q0=p
                term=1
                aux=0
                for node,e in zip(walk,edges):
                    q0+=rates[node]
                    vv=(V if w[e]==1 else pair)[q0]
                    zz=(V[0]*int(q0==0) if w[e]==1 else double0[q0]) if cross[e] else 0
                    aux=aux*vv+term*zz
                    term*=vv
                assert q0==p
                v+=term
                z+=aux
    d=den**6*6**4*len(s)**2
    return F(v,d),F(z,d)

def independent(K,w):
    # Two disconnected cross components, each a single force Wick energy.
    a,b=sorted(x for x in w if x)
    assert sum(w[1:5])==a+b and not w[0] and not w[5]
    diag=first(K)
    i=shell(K)[0]
    marked=[F(),F(4*V[0]*V[i]*412**2,10**6*den**2),F(V[0]*pair[i],2*den**3)]
    v=diag[a-1]*diag[b-1]
    z=diag[a-1]*marked[b-1]+diag[b-1]*marked[a-1]
    div=len(shell(K))*factorial(a)*factorial(b)
    return v/div,z/div

# For at most 5 edges, two free loop momenta suffice.
L=16000
mapping=np.full(2*L+1,-1,dtype=np.int64)
mapping[np.array(list(T))+L]=np.arange(len(T))
energy=np.array(list(T.values()),dtype=np.int64)
vv=np.array([V[k] for k in T],dtype=object)
@cache
def loops(n):
    if n==0:return np.zeros((0,1),dtype=np.int64)
    return np.array(list(product(T,repeat=n)),dtype=np.int64).T
@cache
def span(edges):
    for t in combinations(range(len(edges)),3):
        B=np.zeros((3,3),dtype=np.int64)
        for k,e in enumerate(t):
            i,j=E[edges[e]]
            B[i,k]=1
            if j<3:B[j,k]=-1
        if abs(np.linalg.det(B))<.5:continue
        C=np.rint(np.linalg.inv(B)).astype(np.int64)
        assert np.array_equal(B@C,np.eye(3))
        return t,C
    raise AssertionError(edges)
def plain(K,w):
    es=tuple(i for i,n in enumerate(w) for _ in range(n))
    d=degrees(w)
    if sum(bool(x) for x in w)==2:return independent(K,w)
    if sum(w)==6:return tensor6(K,w)
    t,C=span(es)
    b=loops(len(es)-3)
    H=np.zeros((3,b.shape[1]),dtype=np.int64)
    lines=[None]*len(es)
    for p,e in zip(b,(e for e in range(len(es)) if e not in t),strict=True):
        i,j=E[es[e]]
        H[i]-=p
        if j<3:H[j]+=p
        lines[e]=p
    s=shell(K)
    a=s[0]
    val=zero=0
    for r in s:
        for e,p in zip(t,C@(H+np.array([a,-a,r])[:,None])):
            assert np.max(np.abs(p))<L
            lines[e]=p
        ix=mapping[np.array(lines)+L]
        keep=(ix>=0).all(axis=0)
        z=(np.array(lines)[[cross[e] for e in es],:]==0).sum(axis=0)[keep]
        ix=ix[:,keep]
        amp=np.prod(vv[ix],axis=0)
        for v,dd in enumerate(d):
            if dd==2:
                g=sum(energy[ix[l]] for l,e in enumerate(es) if v in E[e])
                amp*=10*(g-K)-412
        val+=sum(amp)
        zero+=sum(amp*z)
    fac=lin**d.count(1)*F(-1,6)**d.count(3)/(den**sum(w)*len(s)*1000**d.count(2))
    return val*fac,zero*fac

def one(K):
    rows=defaultdict(lambda:[F(),F()])
    for w,coef in diagrams().items():
        a,b=plain(K,w)
        ell=sum(n for n,c in zip(w,cross) if c)
        rows[ell][0]+=a*coef
        rows[ell][1]+=b*coef
    assert set(rows)==set(range(1,7)) and rows[1][0]==rows[1][1]
    assert all(0<=z<=j*a for j,(a,z) in rows.items())
    return dict(diag=list(map(str,first(K))),base=str(sum(first(K))),
                gram={j:list(map(str,p)) for j,p in sorted(rows.items())})
if __name__=='__main__':print(json.dumps({k:one(k) for k in K0},indent=1))
