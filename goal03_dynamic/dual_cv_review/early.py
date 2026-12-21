"""Independent verification of all twenty reported allocations.
Uses exact direction counts and uniform order spacings for the Gaussian maxima."""
from pathlib import Path
import json,sys
from itertools import product,permutations
from math import factorial as fac,prod,comb
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
assert __debug__
base=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(base/'channel_review'))
from group import root,fmt,bridge,W,qD,qC,four,moment

legs=((1,0,0),(-1,-1,0),(1,2,0))
directions={tuple(tuple(g[i]*u[p[i]] for i in range(3)) for u in legs)
            for g in product((-1,1),repeat=3) for p in permutations(range(3))}
def pair(k):return min(k,tuple(-x for x in k))
axes=sorted({a for a,d,c in directions if min(a)==0})
dims=[[(pair(d),pair(c)) for a,d,c in directions if a==i] for i in axes]
assert len(axes)==3 and all(len(x)==4 and len(set(d for d,c in x))==4 for x in dims)
assert len({c for t in dims for _,c in t})==12

@lru_cache(None)
def bare(n):
    if n==0:return F(1)
    if n>2:return moment(0,0,0,n)
    # E(sum |Z_i|²)^n via conditioning, including repeated D moduli across axes.
    total=0
    for seq in product(range(3),repeat=n):
        z=prod(fac(k) for k in Counter(seq).values())
        for legs in product(*(dims[i] for i in seq)):
            total+=z*prod(fac(2*t) for t in Counter(d for d,c in legs).values())
    return total/(48*qC*qD*qD)**n

@lru_cache(None)
def linear(n,z):
    if not n:return F(1)
    # For one row expand four independent copies, then bound max by sum of n-th powers.
    coeff=[]
    for k in range(n+1):
        m=sum(F(8**(k-i)*fac(k+i),fac(i)*96**k)/(z**i*qC**(k-i)*qD**(k+i))
              for i in range(k+1))
        coeff.append(m)
    return 3*fac(n)*sum(prod(coeff[i] for i in parts) for parts in four(n))

@lru_cache(None)
def quad(n,z):
    if not n:return F(1)
    candidates=[]
    # Largest of d independent exponentials is distributed as sum of d
    # independent exponentials of rates q,2q,...,dq (memorylessness).
    for t in (F(3,2),F(2),F(5,2),F(3)):
        u=F(1,384)*(2+t+1/t)
        v=F(2,384)*(1+1/t)/z
        h=[F(1)]+[F()]*n
        for m,w in ((6,v/qD),(12,u/qC)):
            for k in range(1,m+1):
                for i in range(1,n+1):
                    h[i]+=h[i-1]*w/k
        candidates.append(h[n]*fac(n))
    return min(candidates)

def norm(k,z,r):
    if k==3:return root(F(1,2592)/z,F(1,2))
    def moment_at(n):
        if not k:return bare(n)
        return (linear if k==1 else quad)(n,z)
    i=r//2
    a=r/2-i
    x=root(moment_at(i),(1-a)/r)*root(moment_at(i+1),a/r)
    if k==1:
        for n in range(i+1,4):
            x=min(x,root(moment_at(n),F(1,2*n)))
    return x

def verify(term):
    indices=term['degrees']
    m=sum(i*j for i,j in enumerate(indices))
    if m==0:
        assert term['allocation'] is None
        return root(bare(1)*bare(2),F(1,2))
    r,e,z,inv=map(F,term['allocation'])
    assert r>=2 and 1<=z and z**r.numerator<=((45+e)/(18+e))**(2*r.denominator)
    assert inv>=0 and F(m)/r+sum(indices[:3])*inv==1
    cost=root(bridge(W[e],r)/(18+e),F(m)/r)
    for k,x in enumerate(indices):
        if x:
            cost*=norm(k,z,1/inv if inv else None)**x
    return cost*6/prod(fac(i) for i in indices)

def main():
    data=json.loads((base/'early_cv'/'cubic.json').read_bytes())
    assert len(data['terms'])==20
    assert {tuple(row['degrees']) for row in data['terms']}=={p for p in product(range(4),repeat=4) if sum(p)==3}
    sums=Counter()
    for term in data['terms']:
        v=verify(term)
        assert v<=F(term['cost']),term
        sums[sum(i*j for i,j in enumerate(term['degrees']))]+=v
    total=sum(sums.values())
    norm=root(total,F(1,3))
    assert total<=F(data['third_moment']) and norm<=F(data['early_upper'])
    return dict(conditional_second=fmt(bare(1)),conditional_fourth=fmt(bare(2)),
                by_displacement={k:fmt(v) for k,v in sorted(sums.items())},
                third_upper=fmt(total),early_upper=fmt(norm))

if __name__=='__main__':print(json.dumps(main(),indent=2))
