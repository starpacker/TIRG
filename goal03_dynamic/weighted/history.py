"""Original ten-leg history at any lag. Use the joint moment bounds at each endpoint.
Propose Holder allocations by logs; certify only the selected exponents by fractions."""
import sys,json,math
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import prod,comb,lgamma,log,exp
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'coupling'))
from products import power,zmom,PREC,ORDERS,area,UNIT,display

w=json.loads((here.parent/'ten/radii.json').read_bytes(),parse_float=F)['W']
cost=json.loads((here/'moments.json').read_bytes())['costs']
S={int(p):x**int(p) for p,x in w.items()}
S[4]=F(cost['field']['4'])
S[2]=F('.247')**2 # joint full-field bound, from the quadratic estimate in zero_static
T={int(p):F(x) for p,x in cost['gradient'].items()}
T[2]=F('.086788')
K=(9,18,45,0)
def vals(r):
    # Monotonicity of Lp if p<2; interpolating between the two bracketing moments otherwise.
    p=max(F(2),r)
    assert p<=14
    a=max(k for k in S if k<=p)
    b=min(k for k in S if k>=p)
    z=(p-a)/(b-a) if a!=b else F(0)
    def at(k):return T.get(k,81*S[k])
    return power(power(S[a],1-z)*power(S[b],z),r/p),power(at(a),1-z)*power(at(b),z)

@lru_cache(None)
def displacement(ix,x):
    assert 0<x<=1
    m=sum(ix)
    p=F(m)/x
    s,t=vals(p)
    # Averaging over orientations is valid for every fixed displacement.
    angles=[F(1,prod(u**v for u,v in zip(ORDERS,ix)))]
    for j,v in enumerate(ix):
        if v>=2*x:angles.append(F(1,ORDERS[j]**m))
    orient=power(min(angles),x/m)
    def share(deg):
        total=sum(deg)
        return prod(power(v/(total*(1 if j==3 else 2)),v/2)
                    for j,v in enumerate(deg) if v)
    deg=tuple(map(F,ix))
    rates=[share(deg)*power(s,x)]
    if p>=2:
        for j,k in enumerate(K[:3]):
            if ix[j]>=2*x:
                left=tuple(v-2*x*(i==j) for i,v in enumerate(deg))
                rates.append(share(left)*power(t/(2*k),x))
            elif ix[j]:
                y=F(ix[j],2)
                left=tuple(v*(i!=j) for i,v in enumerate(deg))
                rates.append(share(left)*power(t/(2*k),y)*power(s,x-y))
    return orient*min(rates)

@lru_cache(None)
def gaussian(ix,x):
    assert x>0
    return power(prod(zmom(i,F(v)/x,True) for i,v in enumerate(ix)),x)

def choices(ix):
    for d in product(*(range(v+1) for v in ix)):
        g=tuple(i-v for i,v in zip(ix,d))
        yield g,d,prod(comb(i,v) for i,v in zip(ix,d))

den=120
@lru_cache(None)
def table(g,d):
    # Keep rational bounds in table; float only chooses a candidate.
    import numpy as np
    def terms(b,fn):
        if not any(b):return {0:F(1)}
        lo=1 if fn==gaussian else math.ceil(den*sum(b)/14)
        return {k:fn(b,F(k,den)) for k in range(lo,den)}
    gs=terms(g,gaussian)
    ds=terms(d,displacement)
    result={}
    for u,G in gs.items():
        for v,D in ds.items():
            if u+v>den:break
            x=float(G)*float(D)
            if u+v not in result or x<result[u+v][0]:
                result[u+v]=(x,u,v)
    return {p:(gs[u]*ds[v],u,v) for p,(_,u,v) in result.items()}

def main():
    assert __debug__
    terms=[]
    cost=F()
    for i,j in product(choices((0,2,1,0)),choices((1,0,0,6))):
        g,d,c=i
        a,b,f=j
        X,Y=table(g,d),table(a,b)
        k=min((k for k in X if den-k in Y),key=lambda k:float(X[k][0])*float(Y[den-k][0]))
        x,u,v=X[k]
        y,r,s=Y[den-k]
        assert u+v+r+s==den
        price=x*y*c*f
        terms.append(dict(early_displacement=d,late_displacement=b,reciprocal_weights=[u,v,r,s],
                          multiplicity=c*f,abs_moment=display(price)))
        cost+=price
    return dict(scope='single centered far history only, all lags, no chain independence',
                reciprocal_denominator=den,terms=terms,
                absolute_moment=display(cost),area_price=display(UNIT*area()),one_channel=display(UNIT*area()*cost))
if __name__=='__main__':
    print(json.dumps(main(),indent=1))
