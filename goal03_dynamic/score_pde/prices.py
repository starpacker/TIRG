"""Curl source from the same Stein coupling. No trajectory inputs."""
from fractions import Fraction as F
from pathlib import Path
from functools import cache
from math import prod,comb,ceil
from itertools import product
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'collapse'))
from moments import norms,P,sm,c,up,delta,h,out
from weighted import tail,read,rt
from static_mom import grid,d
assert __debug__
assert max(d[i]/k for i,k in grid.items() if k)<=F('6.8832')
@cache
def angle(a,b,m,r):
    n=m+a+b
    if not n:return F(1)
    x=F(n,r)
    H=min(F(b+m),2*x)
    e=min(H,m)
    v=up(F(1,9),(H-e)/2)*up(F('6.8832'),F(m,2))*up(9,m-e)
    opts=[]
    for i,y in enumerate(P[r]):
        z=F(m+b)-H*(1+i)
        if z<0:continue
        q=up(y,H/2)*up(norms[r],x-H/2)
        if z+a:q*=up(F(a,z+a),F(a,2))*up(z/(z+a),z/2)
        opts.append(q)
    return v*min(opts)
@cache
def price(g,v,t,a,b,m):
    n=a+b+m
    opts=[]
    for r in range(2,15,2):
        if r<n or (n==r and g+v+t):continue
        inv=1-F(n,r)
        mix=sm.pair(v,t,inv)
        if mix is None:continue
        opts.append(angle(a,b,m,r)*c.zero(g,inv)*mix)
    assert opts
    return min(opts)
@cache
def raw(g,v):
    return sum(comb(g,a)*comb(2*v,b)*comb(2,m)*price(g-a,2*v-b,2-m,a,b,m)
               for a,b,m in product(range(g+1),range(2*v+1),range(3)))
@cache
def cost(j,d,s):
    return sum(comb(j,b)*d**b*comb(2*(j-b),i)*abs(s)**(2*(j-b)-i)*raw(i,b)
               for b in range(j+1) for i in range(2*(j-b)+1))
@cache
def ratios(K):
    shell={i for i,k in grid.items() if k==K}
    def ratio(l):
        return sum(F((K-k)**2,625) for i in shell
                   if (k:=grid.get(tuple(a-b for a,b in zip(i,l)))) is not None)/d[l]
    return max(ratio(l) for l,k in grid.items() if k)
if __name__=='__main__':
    print(json.dumps(dict(curl=[out(cost(j,delta,0)) for j in range(6)],
       ratios={k:out(ratios(k)) for k in (9,18,45)},
       tails=[out(tail(j,435)) for j in range(6)]),indent=2))
