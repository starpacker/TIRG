"""Rational simplex check of the ordered cubic/covariance terms at each x-cell."""
from pathlib import Path
from itertools import combinations_with_replacement,groupby
from collections import Counter,defaultdict
from math import prod
from fractions import Fraction as F
from functools import cache
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_eight'))
import eight as e
assert e.location==here.parent/'density_eight' and __debug__
legs=((1,0,0),(1,2,0),(-1,-1,0),(-1,-1,0))
assert tuple(e.legs)==legs
D=250000
h=F(1,250)
def q(k):return 2974+9000*sum(z*z for z in k)
def plus(k,b):return tuple(x+y for x,y in zip(k,b))
def minus(k):return tuple(-x for x in k)
@cache
def simplex(r,rates):
    """On a single cell r units to the right, increasing vertex times.
    Coordinates are measured from x=p+u, not the left end of the cell.
    The exponent t+b*u is stored before division by D.
    """
    d=len(rates)
    suffix=[-sum(rates[i:])for i in range(d+1)]
    assert len(set(suffix))==len(suffix)
    out=Counter()
    for a in suffix:
        lam=F(D**d,prod(a-b for b in suffix if a!=b))
        if r:out[a-r*sum(rates),sum(rates)]+=lam
        else:out[a,-a]+=lam
    return out
def mul(P,Q):
    out=Counter()
    for (x,y),v in P.items():
        if v:
            for (a,b),w in Q.items():
                out[x+a,y+b]+=v*w
    return out
def integer_weight(nz,ny):
    # -1/6 times 3 ordered positions for a surviving nonzero, one for a uniform.
    assert nz>=0 and ny>=0
    return -F(3*nz+ny,6)
def clear(v):return {k:w for k,w in v.items()if w}
@cache
def terms(T,p,i,l):
    k,b=legs[i],legs[l]
    pair=(minus(b),plus(k,b))
    assert all(2974<q(j)<=83974 for j in pair) and pair[0]!=pair[1]
    d={'S':sum(map(q,pair))+2974-q(k),'C':-2*q(b),'P':5948}
    classes=Counter()
    money=Counter()
    active=sum(f>p for f in T)
    # Build from the first (latest) vertex downwards. S = split, C = a single
    # cross contraction, P = the non-splitting cubic above x.
    for order in ['PSC','SPC','SCP']:
        for low in combinations_with_replacement(range(p,max(T)),3):
            cells=dict(zip(order,reversed(low)))
            if cells['S']>=T[i] or cells['C']>=T[l]:continue
            # The cross contact requires S above C, enforced by order.
            a=1
            dn=ny=0
            for v in order:
                n=dn+sum(f>cells[v] for f in T)
                if v=='S':
                    a*=F(-6,6) # distinct nonzero pair, distinct uniform
                    dn+=1
                    ny+=1
                elif v=='C':
                    assert n>=2
                    a*=2
                    dn-=2
                else:
                    a*=integer_weight(n,ny)
                    ny+=2
            assert (dn,ny)==(-1,3)
            a*=integer_weight(active+dn,ny)
            # Delta and the three drift insertions each get h.
            poly={(0,0):a*h**4/(h*h)}
            for cell,group in groupby(zip(low,reversed(order)),lambda x:x[0]):
                rates=tuple(d[v] for _,v in group)
                poly=mul(poly,simplex(cell-p,rates))
            money.update(poly)
            classes[order]+=1
    return clear(money),classes
def run():
    compare=Counter()
    combined=defaultdict(Counter)
    count=entries=0
    geom=Counter()
    for T,w in e.g.weights().items():
        for p in range(max(T)):
            A=[u for u,t in enumerate(T) if t>p]
            base=-sum(q(legs[u])*(T[u]-p)for u in A)
            slope=sum(q(legs[u])for u in A)
            for i in A:
                for l in A:
                    if i==l:continue
                    count+=1
                    actual,classes=terms(T,p,i,l)
                    compare.update(classes)
                    ref=clear({z:-len(A)*h*h*y for z,y in e.shape(T,p,i,l).items()})
                    assert actual==ref,(T,p,i,l,actual,ref)
                    entries+=len(actual)
                    pair=q(legs[i]),q(legs[l])
                    geom[pair]+=1
                    label=e.canonical(tuple((k,-3 if j==i else -1 if T[j]>p else T[j]) for j,k in enumerate(legs)))
                    for (x,y),v in actual.items():
                        combined[pair,p,label][x+base,y+slope]+=v*w
    old,N=e.raw()
    assert N==count==440
    assert {key:clear(z)for key,z in combined.items()}=={(u,p,label):clear(row)for u,s in old.items()for (p,label),row in s.items()}
    return dict(cells=count,coefficients=entries,orders=compare,merged=len(combined),
                terms={str(k):v for k,v in sorted(geom.items())},unit=str(h*h))
if __name__=='__main__':print(json.dumps(run(),indent=1))
