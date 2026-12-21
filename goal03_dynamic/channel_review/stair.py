"""Survival integration on threshold axis, independently of producer's quantile scan."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil
from pathlib import Path
import json
assert __debug__
base=Path(__file__).resolve().parent.parent
lo=F('2.5066282746310005024157652')
hi=lo+F(1,10**25)
def atan(x,n):
    return sum(F((-1)**i,(2*i+1)*x**(2*i+1)) for i in range(n))
assert lo**2<32*atan(5,28)-8*atan(239,13)<32*atan(5,29)-8*atan(239,12)<hi**2
unit=10**55

@lru_cache(None)
def big_exp(h):
    # Integer flooring of the Taylor coefficients of exp(h) with h>=0.
    assert h>=0
    t=unit
    for k in range(240,0,-1):
        t=unit+(t*h.numerator)//(k*h.denominator)
    return F(t,unit)

@lru_cache(None)
def prob(x):
    if x<0:
        a,b=prob(-x)
        return 1-b,1-a
    if x>4:return F(),1/(lo*x*big_exp(x*x/2))
    if x==0:return F(1,2),F(1,2)
    # Bracket integral of exp(-t²/2) on [0,x]. The two final
    # partial sums alternate, regardless of initial growth.
    h=x*x/2
    v=x
    total=F()
    for i in range(96):
        total+=v/(2*i+1)
        v*=-h/(i+1)
    a=F(1,2)-(total+v/193)/lo
    b=F(1,2)-total/hi
    assert 0<a<=b<F(1,2)
    return a,b

def slope(k,q):
    v=F((prob(q)[0]*163840*10**8)//1,10**8)
    assert v>k
    if not k:return v
    # Reduce v/k by powers of two before bounding log to keep series short.
    def L(x):
        z=(x-1)/(x+1)
        assert 0<=z<=F(1,3)
        return 2*(sum(z**j/j for j in range(1,46,2))+z**47/(47*(1-z*z)))
    j=0
    while v>k*2**(j+1):j+=1
    return v-k-k*(j*L(F(2))+L(v/(k*2**j)))

def fmt(x,upper=True):
    den=10**28
    y=ceil(x*den) if upper else x*den//1
    return str(y//den)+'.'+str(y%den).zfill(28)

def review(file):
    obj=json.loads((base/file).read_bytes())
    qs=[F(x,10000) for x in obj['q_1e4']]
    ks=obj['k']
    ts=[F(j,16) for j in obj['t_16']]
    assert len(qs)==len(ks)==37 and ks[0]==0 and max(ts)==8
    assert all(t>=0 for t in ts)
    exponent=min(slope(k,q) for k,q in zip(ks,qs))
    assert exponent>20
    n=(len(ts)+1)*len(ks)*len(obj['bounds'])
    if 'risk' in obj:
        n+=3*3*16*len(obj['risk']['pilot_k'])
        assert set(obj['risk']['pilot_k'])<=set(ks)
    assert n/big_exp(F(20))<F('.00003')
    surv=[[(ceil(prob(q+t)[1]*unit)) for q in qs] for t in ts]
    results={}
    for key,values in obj['rank_1e15'].items():
        B=values[-1][0]
        seq=sorted((z,r) for row,s in zip(values[:-1],surv,strict=True) for z,r in zip(row,s,strict=True))
        assert all(0<z<=B for z,r in seq)
        above=unit
        last=total=0
        for z,r in seq+[(B,0)]:
            total+=(z-last)*above
            above=min(above,r)
            last=z
        regular=F(total,unit*10**15)
        a=2*F(key)+4
        L=8+qs[0]
        assert 8*L+1>a
        remote=F(B,10**15)*a/(L*(8*L+1-a)*lo*big_exp(L*L/2))
        refs=obj['bounds'][key]
        assert regular<=F(refs['integral']) and remote<=F(refs['tail'])
        assert regular+remote<=F(refs['cost'])
        results[key]=dict(body=fmt(regular),tail=fmt(remote),total=fmt(regular+remote))
    return dict(checks=n,minimum_exponent=fmt(exponent,False),risk=fmt(n/big_exp(F(20))),prices=results)

if __name__=='__main__':
    print(json.dumps(dict(force=review('force_cv/costs.json'),channel=review('channel/rates.json')),indent=2))
