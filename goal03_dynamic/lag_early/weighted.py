"""Use the upper on the physical transition of the late weight at the early endpoint."""
from pathlib import Path
import sys,json,math
from fractions import Fraction as F
from math import prod,comb,ceil
from functools import lru_cache
from itertools import combinations_with_replacement as multiset,product
from collections import Counter
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'early_cv'))
from cubic import moment,norm,up,s,moments,interpolate,q
delta=F('.115')
vol=Counter(9*sum(a*a for a in z) for z in product(range(-3,4),repeat=3) if 0<sum(a*a for a in z)<=9)
assert sum(vol.values())==122
@lru_cache(None)
def energy(r):
    if not r:return F(1)
    return s.ceilq(sum(comb(r-1,j-1)*2**(j-1)*math.factorial(j-1)*
          sum(n/(k+q[0])**j for k,n in vol.items())*energy(r-j) for j in range(1,r+1)))
@lru_cache(None)
def normal(m,inv,kind):
    if not m:return F(1)
    assert inv>0
    l=ceil(F(m)/inv/2)
    def val(j):
        if kind=='zero':return F(prod(range(1,2*j,2)))/q[0]**j
        return energy(j)
    a=(m-(2*l-2)*inv)/2
    return up(val(l),a)*up(val(l-1),inv-a)
@lru_cache(None)
def dist(a,b,m,r):
    n=a+b+m
    # a zero W legs, b unweighted transverse W legs and m from the two shells.
    total=F(n)/r
    h=min(F(m),2*total)
    g=min(F(b),2*total-h)
    c=h+g
    exponent=h/m if m else F()
    z=F(int(2.5**float(exponent)*100),100)
    while z**exponent.denominator>F(5,2)**exponent.numerator:z-=F(1,100)
    assert 1<=z
    v=up(F(1,18),h/2)*up(F(1,9),g/2)
    if n>c:
        v*=up(F(a)/(n-c),F(a,2))*up((n-a-c)/(n-c),F(n-a-c)/2)
    if c:
        v*=up(min(interpolate(t,r) for k,t in moments.items() if k),c/2)
    if total>c/2:
        v*=up(interpolate(moments[0],r),total-c/2)
    return v,z
def gnorm(count,z,w,inv):
    n=sum(count[:3])
    if not w and not n:return F(1)
    if inv<=0:raise ValueError
    if not n:return normal(w,inv,'field')
    candidates=[]
    for ratio in ([F(1)] if not w else [F(2,3),F(4,5),F(1,2)]):
        a=inv*ratio/n
        if a<F(1,24) or (w and inv*(1-ratio)<F(1,42)):continue
        G=normal(w,inv*(1-ratio),'field')
        for k in (0,1,2):
            if count[k]:G*=norm(k,z,a)**count[k]
        candidates.append(G)
    if not candidates:raise ValueError
    return min(candidates)
@lru_cache(None)
def entry(count,a,b,g,w):
    m=sum(k*i for k,i in enumerate(count))
    n=a+b+m
    nonzero=sum(count[:3])+w
    out=[]
    for r in ([F(2)] if not n else sorted(set([F(i) for i in range(max(2,n),15)]+[F('4.8'),F(120,19)]))):
        if r<n:continue
        inv=1-F(n)/r
        if (nonzero or g) and (inv<=0 or (g and inv<F(1,10))):continue
        v,z=dist(a,b,m,r)
        v*=up(F(4,27*384)/z,F(1,2))**count[3]
        if g:v*=normal(g,inv,'zero')
        try:
            v*=gnorm(count,z,w,inv)
        except ValueError:continue
        out.append((v,r))
    assert out,(count,a,b,g,w)
    return min(out)
def cone(j):
    # (G+u)^2 + delta (||Z_perp||+||W_perp||)^2
    for r in range(j+1):
        for a in range(2*r+1):
            for b in range(2*(j-r)+1):
                yield (a,b,2*r-a,2*(j-r)-b),comb(j,r)*delta**(j-r)*comb(2*r,a)*comb(2*(j-r),b)
def control(l):
    out=[]
    for j in range(l+1):
        values=[]
        for pair in multiset(range(4),2):
            count=tuple(pair.count(i) for i in range(4))
            cost=sum(c*entry(count,*t)[0] for t,c in cone(j))
            values.append(cost*(2 if pair[0]!=pair[1] else 1))
        out.append(sum(values))
    return out
def main():
    assert __debug__
    values=control(3)
    reports=[]
    for l in [1,2,3]:
        for c in (F(),F('.125'),F('.5')):
            extra=c+F('.012')*(F('30.41')+4*(l-1))
            total=sum(comb(l,j)*extra**(l-j)*values[j] for j in range(l+1))
            reports.append(dict(l=l,c=str(c),early=s.out(s.rt(total))))
    return dict(delta=str(delta),weighted_moments=list(map(s.out,values)),entries=entry.cache_info().currsize,runs=reports)
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
