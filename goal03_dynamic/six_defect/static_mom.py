"""Static powers of the anisotropic weight, with and without squared curl."""
from fractions import Fraction as F
from math import comb,ceil,prod,factorial
from functools import lru_cache
from itertools import product
from collections import Counter
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'channel'))
from orbit import moments,interpolate,up
def load(path):return json.loads((here.parent/path).read_bytes())
def out(v):
    n=ceil(v*10**14)
    return str(n//10**14)+'.'+str(n%10**14).zfill(14)
def trim(v):return F(ceil(v*10**20),10**20)
mass=F('2.974')
delta=F('.115')
grid={i:9*sum(a*a for a in i) for i in product(range(-3,4),repeat=3) if sum(a*a for a in i)<=9}
d={i:sum(F((j-k)**2,625) for u,j in grid.items() if (k:=grid.get(tuple(a+b for a,b in zip(u,i)))) is not None) for i in grid}
assert max(d[i]/k for i,k in grid.items() if k)==F('6.8832')
lam=[Counter([1/mass]),Counter(1/(mass+k) for k in grid.values() if k),
     Counter(d[i]/(mass+k) for i,k in grid.items() if k)]
@lru_cache(None)
def cumulant(i,p):
    return trim(2**(p-1)*factorial(p-1)*sum(n*w**p for w,n in lam[i].items()))
@lru_cache(None)
def gauss(i,m):
    if not m:return F(1)
    return trim(sum(comb(m-1,a-1)*cumulant(i,a)*gauss(i,m-a) for a in range(1,m+1)))
@lru_cache(None)
def norm(i,p,s):
    if not p:return F(1)
    assert s>0
    n=ceil(F(p,2)/s)
    if n>55:return None
    x=F(p,2)-(n-1)*s
    return up(gauss(i,n),x)*up(gauss(i,n-1),s-x)
@lru_cache(None)
def pair(a,b,e):
    if not a:return norm(2,b,e)
    if not b:return norm(1,a,e)
    vals=[]
    for w in [F(a,a+b),F(1,2),F(2,3),F(1,3)]:
        l=norm(1,a,e*w)
        r=norm(2,b,e*(1-w))
        if l is not None and r is not None:vals.append(l*r)
    return min(vals,default=None)
@lru_cache(None)
def joint(r,e):
    return interpolate(moments[e],r)
@lru_cache(None)
def price(g,z,c,a,b,h):
    # g,z,c are Gaussian degrees. a,b,h are longitudinal, transverse and curl displacement legs.
    m=a+b+h
    vals=[]
    for r in sorted(set(map(F,[*range(max(2,m),15),F('4.8'),F(120,19)]))):
        if r<m:continue
        inv=1-F(m)/r
        if not inv and g+z+c:continue
        x=norm(0,g,inv)
        y=pair(z,c,inv)
        if x is None or y is None:continue
        pay=F(min(b+h,2*(1-inv)))
        e=F(min(pay,h))
        price=x*y*up(F('6.8832'),F(h,2))*up(F(81),(h-e)/2)*up(F(1,9),(pay-e)/2)
        if m>pay:
            price*=up(F(a,m-pay),F(a,2))*up(F(b+h-pay,m-pay),F(b+h-pay,2))
        if pay:
            price*=up(min(joint(r,E) for E in (1,F('.1'))),pay/2)
        if 1-inv-pay/2:price*=up(joint(r,0),1-inv-pay/2)
        vals.append(price)
    assert vals,(g,z,c,a,b,h)
    return min(vals)
@lru_cache(None)
def moment(j,k=0):
    total=0
    for l in range(j+1):
        for a,b,h in product(range(2*l+1),range(2*(j-l)+1),range(k+1)):
            raw=price(2*l-a,2*(j-l)-b,k-h,a,b,h)
            total+=raw*comb(j,l)*delta**(j-l)*comb(2*l,a)*comb(2*j-2*l,b)*comb(k,h)
    return total
if __name__=='__main__':
    print(json.dumps({'U':[out(moment(j)) for j in range(8)],'U_curl':[out(moment(j,2)) for j in range(4)]},indent=2))
