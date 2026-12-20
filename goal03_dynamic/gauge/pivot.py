"""Eliminate curl projections with the unmodified finite volume. Exact interval endpoints."""
import json,sys,gzip
from pathlib import Path
from itertools import combinations,permutations
from fractions import Fraction as F
from collections import Counter,defaultdict
from functools import lru_cache
from math import prod,factorial,ceil
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'triangle2'))
import moments as m
import static_price as s
from static_price import DEN,K,q,sums,ball,fmt
cols=(2,3,4,6)
rot=s.rotations()
neg=lambda i:122-i
@lru_cache(None)
def orbit(word):
    O={tuple(sorted(A[i] for i in word)) for A in rot}
    return min(O),len(O)

@lru_cache(None)
def pivots(l,r):
    if not K[l] or not K[r]:return ()
    choices=[]
    for i in range(123):
        j=sums[l][neg(i)]
        if j is None or K[i]>=K[j] or r in (i,j):continue
        if any(sums[r][a] is not None and K[r]!=K[a] for a in (i,j)):continue
        assert sums[i][j]==l
        choices.append((i,j))
    return choices

def pivot(word):
    candidates=[]
    for a,b in permutations(range(len(word)),2):
        l,r=word[a],word[b]
        for i,j in pivots(l,r):
            rest=tuple(t for h,t in enumerate(word) if h not in (a,b))
            factor=(K[i]-K[j])*q[r]/25
            # Proposed minimum gamma cost, before averaging over the cube group.
            norm=prod(factorial(v) for v in Counter(rest).values())
            norm*=sum(s.qm[x]*(1+rest.count(x)) for x in (i,j,r))
            divisor=prod(s.qm[h] for h in rest)*(K[i]-K[j])**2*s.qm[r]**2
            candidates.append((F(norm,divisor),l,r,i,j,rest,factor))
    return min(candidates) if candidates else None

def table():
    a=defaultdict(lambda:[F(),F()])
    for w,sz,*v in m.coeff['rows']:
        w=tuple(w)
        assert orbit(w)==(w,sz)
        a[w]=[F(sum(v[2*i+t] for i in cols),DEN) for t in (0,1)]
    return a

def mul(x,f):
    return [f*u for u in (x if f>=0 else reversed(x))]
def scale(x):
    return [str(k) for k in x]
def run():
    assert __debug__
    target=table()
    history=[]
    gone=Counter()
    lower=Counter()
    for degree in (5,4,3):
        for w in sorted([key for key in target if len(key)==degree]):
            pick=pivot(w)
            if pick is None:continue
            _,l,r,i,j,M,c=pick
            x=target.pop(w)
            coeff=mul(x,1/c)
            history.append([w,i,j,r,M,scale(coeff)])
            gone[degree]+=1
            # X_l times :X_r M: raises l, and contracts all opposite legs.
            n=(M+(r,)).count(neg(l))
            if n:
                lower[degree-2]+=1
                reduced=list(M+(r,))
                reduced.remove(neg(l))
                u,_=orbit(tuple(reduced))
                target[u]=[v+y for v,y in zip(target[u],mul(x,-n/q[l]))]
    # Independent reconstruction including the other curl pairings.
    audit=defaultdict(lambda:[F(),F()])
    for w,val in target.items():audit[w]=val[:]
    for word,i,j,r,M,c in history:
        x=list(map(F,c))
        for a,b,t in [(i,j,r),(j,r,i),(r,i,j)]:
            l=sums[a][b]
            if l is None or K[a]==K[b]:continue
            y=mul(x,q[t]*(K[a]-K[b])/25)
            key,_=orbit(M+(t,l))
            assert word==key
            for h,z in enumerate(y):audit[key][h]+=z
            v=M+(t,)
            if neg(l) in v:
                W=list(v)
                W.remove(neg(l))
                key,_=orbit(tuple(W))
                for h,z in enumerate(y):audit[key][1-h]+=z*v.count(neg(l))/q[l]
    original=table()
    for key,val in original.items():
        assert audit[key][0]<=val[0]<=val[1]<=audit[key][1]
    assert max(abs(y) for w,v in audit.items() for y in [v[0]-original[w][0],v[1]-original[w][1]])<F('1e-10')
    assert original[()]==target[()]
    # Use the existing exact displacement certificate on the residual only.
    rows=[]
    for w,(l,u) in target.items():
        v=[0]*14
        v[4],v[5]=l*DEN//1,ceil(u*DEN)
        rows.append([w,orbit(w)[1],*v])
    prior=m.coeff
    m.coeff={'rows':rows}
    try:
        T,Z=m.cache()['trial_QA']
    finally:
        m.coeff=prior
    field,grad=m.budgets()
    field[2]=F('.247')**2
    terms=m.estimate(T,field,grad)
    cost=sum(t[0] for t in terms)
    result=dict(scope='static gauge only, physical remainder open',
                original_orbits=len(original),removed_by_degree=dict(gone),
                lower_contractions_by_degree=dict(lower),remaining=len(target),
                gaussian=[fmt(Z[0]),fmt(Z[1],-1)],
                static_change_by_order=[fmt(t[0],-1) for t in terms],
                static_change_upper=fmt(cost,-1),
                physical_remaining=[fmt(Z[0]-cost),fmt(Z[1]+cost,-1)],
                residual_Wick=[[w,scale(v)] for w,v in sorted(target.items())])
    return result,history
if __name__=='__main__':
    result,history=run()
    path=here/'pivots.json.gz'
    raw=json.dumps(history,separators=(',',':')).encode()
    if '--write' in sys.argv:
        path.write_bytes(gzip.compress(raw,mtime=0))
    else:assert raw==gzip.decompress(path.read_bytes())
    print(json.dumps(result,indent=1))
