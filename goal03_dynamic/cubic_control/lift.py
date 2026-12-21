"""Lift a stationary correction by two degrees, on exact signed cubic orbits."""
from pathlib import Path
from math import prod,comb,lcm,factorial
from fractions import Fraction as F
from functools import cache
from collections import Counter,defaultdict
from itertools import combinations
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'a_tri'))
import joint as j
S=j.S
X=S.order
Z=X.index(S.zero)
id0={x:i for i,x in enumerate(X)}
assert Z==61 and all(X[122-i]==S.neg(k) for i,k in enumerate(X))
zero=S.zero
scale=10**30
def enc(H):return bytes(sorted(id0[k] for k in H))
def dec(v):return tuple(X[i] for i in v)
def read(n):return j.read(n)
trans=[bytes.maketrans(bytes(range(123)),bytes(id0[g[x]] for x in X)) for g in S.transforms]
assert len(set(trans))==48
first=[min(g[i] for g in trans) for i in range(123)]
hits=[sum(1<<a for a,g in enumerate(trans) if g[i]==first[i]) for i in range(123)]
@cache
def subset(mask):return tuple(g for i,g in enumerate(trans) if (mask>>i)&1)
def canon(v):
    if not v:return b''
    first0=first
    a=min(map(first0.__getitem__,v))
    o=0
    for i in v:
        if first0[i]==a:o|=hits[i]
    return min(bytes(sorted(v.translate(g))) for g in subset(o))
@cache
def freq(i):return 500*j.S.q[X[i]]
q=tuple(int(freq(i)) for i in range(123))
assert all(q[i]==freq(i) for i in range(123))
def rate(H):return sum(q[i] for i in H)
def mom(I):return S.total(dec(I))
def code(i):return i[0]+64*i[1]+4096*i[2]
ix={code(k):id0[k] for k in X}
w=tuple(map(code,X))
def mul(U):
    m=prod(factorial(f) for f in Counter(U).values())
    return m
L=lcm(*q)
B=3000*L**3*S.lin.denominator*S.bias.denominator
@cache
def replacement(t,m):
    # t is the required total momentum of the new legs in base 64.
    if m==0:return ((b'',1),) if t==0 else ()
    if m==1:return ((bytes([ix[t]]),1),) if t in ix else ()
    if m==2:return tuple((bytes([i,k]),2-int(i==k)) for i in range(123) if (k:=ix.get(t-w[i],-1))>=i)
    if m==3:
        return tuple((bytes([i,l,k]),(1 if i==k else 3 if i==l or l==k else 6)) for i in range(123) for l in range(i,123)
                if (k:=ix.get(t-w[i]-w[l],-1))>=l)
    raise ValueError(m)
@cache
def vertex(a,C,k):
    # Constant, linear and contracted terms. C is a tuple of labelled old contracted legs.
    t=w[a]+sum(w[i] for i in C)
    inv=F(500**len(C),prod(q[i] for i in C))
    n=len(C)+k
    base=B*inv
    if n in (0,1):base*=[S.bias,S.lin][n]
    if n==3:base*=-F(1,6)
    if n==2:base*=F(1,500)
    base*=factorial(n)//factorial(k)
    assert base.denominator==1
    out=[]
    for R,z in replacement(t,k):
        x=z*base.numerator
        if n==2:
            y,v=tuple(122-i for i in C)+tuple(R)
            x*=-90*S.dot(X[y],X[v])-206
        out.append((R,x))
    return tuple(out)
def without(H,I):
    return bytes(v for r,v in enumerate(H) if r not in I)
def column(H):
    assert H and mom(H)==zero and canon(H)==H
    D=defaultdict(int)
    D[H]-=rate(H)*(B//500)
    for a,an in Counter(H).items():
        R=H.replace(bytes([a]),b'',1)
        for b in range(4):
            for C,mm in Counter(bytes(R[i] for i in pos) for pos in combinations(range(len(R)),b)).items():
                U=R
                for v in C:U=U.replace(bytes([v]),b'',1)
                for k in range(4-b):
                    for s,y in vertex(a,C,k):D[canon(U+s)]+=an*mm*y
    return D
def assemble_input():
    names=list(j.tags)
    assert names==read('a_tri/joint')['tags']
    j.extend()
    cols=[enc(u) for u in j.tags.values()]
    coeff={enc(j.tags[name]):tuple(map(F,j.bounds[name])) for name in names}
    for label,h,l,r in read('cubic_mean/extra')['rows']:
        H=enc(tuple(map(tuple,h)))
        assert H==canon(H)
        if label:
            assert label in ('H3','H4') and enc(j.tags[label])==H
            continue
        assert H not in coeff and H.count(Z)==3 and len(H) in (6,8)
        coeff[H]=F(l),F(r)
        if H not in cols:cols.append(H)
        else:assert H==enc(j.tags['T3'])
    assert len(cols)==len(set(cols))==102 and len(coeff)==80
    assert all(0<=r-l<=F('2e-30') for l,r in coeff.values())
    return cols,coeff
def floor_int(v):
    assert v.denominator==1
    return v.numerator
def trial():
    import numpy as np
    cols,coeff=assemble_input()
    A=np.empty((len(cols),len(cols)),dtype=float)
    b=np.array([float(coeff.get(u,(0,))[0]) for u in cols])
    for k,H in enumerate(cols):
        C=column(H)
        A[:,k]=[C.get(u,0)/B for u in cols]
    x=np.linalg.solve(A,-b)
    return [[v.hex(),str(round(z*scale))] for v,z in zip(cols,x)]
def expanded(cols,coeff,c):
    D=defaultdict(int)
    for H,(v,r) in coeff.items():
        D[H]=floor_int(v*scale*10)*B
    for U,u in zip(cols,c,strict=True):
        for v,b in column(U).items():
            D[v]+=b*10*u
    return D,scale*10*B
if __name__=='__main__':
    print(json.dumps(trial(),indent=1))
