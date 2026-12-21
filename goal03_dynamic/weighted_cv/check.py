"""Exact weighted drift certificates. Floating search results are unnecessary."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
from math import comb
from functools import lru_cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'tail_cv'))
from verify import P,y,v,z,U,upper,convert,certify
from static_mom import grid,d,delta,price,out
from weighted import tail,read,rt
from history import semigroup,sized
assert __debug__

# K, order: total mass penalty, target-shell penalty, and nonnegative weights at .115 and .125.
prices={
(9,1):(1.02,10.95,0,.0003542),
(9,2):(26,100,0,.009371),
(9,3):(515,745,0,.188018),
(18,1):(1.2,9.2,.0001154,.0002832),
(18,2):(28,70,.002759,.006772),
(18,3):(501,339,.049892,.122469),
(45,1):(.75,8.3,.0001298,.0001172),
(45,2):(16.4,53,.002944,.002659),
(45,3):(280,116,.047994,.047925)}
@lru_cache(None)
def mixed(i,j):
    return sum(comb(2*i,a)*comb(2*j,b)*comb(2,h)*price(2*i-a,2*j-b,2-h,a,b,h)
               for a in range(2*i+1) for b in range(2*j+1) for h in range(3))
@lru_cache(None)
def curl(n,r):
    return sum(comb(n,j)*r**j*mixed(n-j,j) for j in range(n+1))
@lru_cache(None)
def fee(r,e):
    return curl(3,r)/4+9*(F('.15')+r/2)/e*curl(2,r)+F('.01')*max(1,r/delta)**3*tail(3,435)
def poly(K,p):
    A,B,x1,x2=map(lambda a:F(str(a)),prices[K,p])
    c=F('.188')
    assert min(A,B,x1,x2)>=0
    assert 1-F('.03058')*rt(435)-F('.0004')*435>c and F('.008')/(1-c)<F('.01')
    assert max(F(k*k,625)/d[i] for i,k in grid.items() if k)==F('.15')
    rows=[(x1,F('.115')),(x2,F('.125'))]
    e=F('.7') if K==9 else F(1)
    stats={}
    for target in (0,1):
        for k in (9,81):
            rate=target*(1+c*K)
            G=A+target*(B-U**p)+sum(x*((rate-e)*(y*y+r*v)**3-upper(3,r,F(),k,False)/2) for x,r in rows)
            stats[str((target,k))]=[certify(convert(G,sgn,ax)) for sgn in (-1,1) for ax in (0,1)]
    charges=sum(x*fee(r,e) for x,r in rows)
    base=read('six_defect/weighted.json')
    v0=F(base['mode'][str(K)][0]['upper'])
    tot=F(base['W'][0])
    assert tot<=F('1.188407')
    result=(A*tot+charges)/sized[K]+B*v0
    return dict(upper=out(result),source=out(charges),cover=stats)
def run():
    base=read('six_defect/lyap_price.json')
    results={}
    for K in (9,18,45):
        data={p:poly(K,p) for p in (1,2,3)}
        q=[F(base['mode'][str(K)][0]['upper'])]+[F(r['upper']) for r in data.values()]
        for j in range(1,4):assert q[j]<F(base['mode'][str(K)][j]['upper'])
        rows=[]
        for a in base['history'][str(K)]:
            ell=a['l']
            x=F(a['legs'])
            rows.append(dict(l=ell,velocity=out(x*rt(semigroup(ell,q)))))
        results[K]=dict(weighted=data,history=rows)
    return results

if __name__=='__main__':print(json.dumps(run(),indent=2))
