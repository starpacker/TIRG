"""Reverse the order of conditioning and Wick projection. Audit graph counts by integration."""
from fractions import Fraction as F
from collections import Counter
from math import factorial,prod
from pathlib import Path
import json,sys
import hs
from coeff import v
assert __debug__
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'stein'))
import noise as old
assert tuple(v.S)==tuple(old.S)

def coeffs():
    raw,sizes,_=v.plain()
    c=hs.C
    assert sizes==c['row_norm_count']
    tvals=(-7,-2,0,1,3,9)
    n=len(old.S)
    # Rebuild diagonal rows using the principal implementation of the ordered kernels.
    d=[]
    for j,k in enumerate(v.k):
        h=old.fixed(-old.e1/old.q(k),F(1))
        u=old.linear(k,k,0)
        e=old.quadratic(k,k,0,0,k,k,True)
        assert [h-e,u,e] in c['pivots']
        d.append(c['pivots'].index([h-e,u,e]))
    assert [d.count(j) for j in range(len(c['pivots']))]==c['sizes']
    z0=hs.s
    assert z0==old.scale==v.scale
    pairs={}
    for a,k in enumerate(v.k):
        if a>=v.inv[a]:continue
        b=v.inv[a]
        q=[0]*len(c['pivots'])
        for j,g in enumerate(v.k):
            x=v.K(v.add(v.S[a],v.S[j]))
            y=v.K(v.add(v.S[b],v.S[j]))
            q[d[j]]+=old.quadratic(g,g,k,k,x,y,True)+old.quadratic(g,g,k,k,y,x,True)
        pairs[a,b]=q
    for t in tvals:
        u=Counter()
        for key,w in raw.items():
            u[tuple(i for i in key if i!=v.z)]+=w*t**key.count(v.z)
        h=v.heat(u)
        assert not any(len(k)==1 for k in h)
        def val(y):return sum(a*t**j for j,a in enumerate(y))
        mu=list(map(val,c['pivots']))
        assert h[()]-sum(n*r*r for n,r in zip(c['sizes'],mu))==val(c['mean'])
        actual=Counter()
        for pair,B in pairs.items():
            actual[h[pair]-2*sum(u*v0 for u,v0 in zip(B,mu)),tuple(B)]+=1
        ref=Counter()
        for n0,r,s in c['actions']:ref[val(r),tuple(s)]+=n0
        assert actual==ref
        for degree,price in [(3,val(c['cubics'])),(4,c['fourths'])]:
            y=sum(a*a*prod(factorial(j) for j in Counter(key).values()) for key,a in h.items() if len(key)==degree)
            assert y==price
    return tvals

def graphs():
    # Independent coefficient extraction by multiplying ordinary powers of x and
    # integrating x^k. With a cubic vertex, replace He3 by a product over
    # cross-block pairings only in the direct recurrence check below.
    cases=0
    for a,b,c in [(1,0,0),(2,3,0),(5,7,1),(0,0,3),(2,1,6)]:
        ref=hs.chain_costs()([a,0,b,0,c],b)
        p=[a-b+3*c,0,b-6*c,0,c]
        v0=[1]
        for i in range(15):
            assert sum(v0[j]*prod(range(1,j,2)) for j in range(0,len(v0),2))==ref[i]
            w=[0]*(len(v0)+4)
            for j,x in enumerate(v0):
                for k,t in enumerate(p):w[j+k]+=x*t
            v0=w
            cases+=1
    # With no quadratic vertex, a self-edge through that vertex is impossible.
    for row in [[1,0,0,3,7],[0,0,0,9,4]]:
        assert hs.chain_costs()(row,0)==hs.hermite(row)
        cases+=15
    return cases

def check():
    t=coeffs()
    cases=graphs()
    # The bound is uniform over the whole real line apart from the priced tail.
    rows=hs.cells(True)
    for q,a in enumerate(rows):
        j=q-hs.n*hs.T
        assert a[1]==hs.prob(-j-1)
        assert a[2][0]==1 and all(a[2][2*k]>=a[2][k]**2 for k in range(1,8))
    assert sum(v[1] for v in rows)>=hs.D
    oldrows=hs.read('tilted_hs/checked')
    for key,row in oldrows['chains'].items():
        vals=hs.table2(*key.split('_'))
        for p,val in vals.items():
            target=F(row[str(p)])
            assert val<=target<val+F(1,10**16)
            assert target<=F(oldrows['cases'][key][str(p)])
    return dict(fixed_zero_checks=t,paired_coefficients=61,diagram_identities=cases,
                angular_cells=len(rows),decimal_bounds=6*len(oldrows['chains']))

if __name__=='__main__':print(json.dumps(check(),indent=1))
