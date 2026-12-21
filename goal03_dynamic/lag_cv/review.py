"""Independent l=2 recomputation. No imports from lag_early or early_cv."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import factorial as fac,prod,comb,ceil
from itertools import product
from collections import Counter
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'channel'))
from orbit import moments
assert __debug__
D=10**18
@lru_cache(None)
def up(x,t):
    t=F(t)
    i,j=t.numerator,t.denominator
    assert x>=0 and t>=0
    if x==0:return F(1 if i==0 else 0)
    k=max(1,ceil(D*float(x)**float(t)))
    y=x.numerator**i*D**j
    b=x.denominator**i
    while k**j*b<y:k+=max(1,k//10**14)
    return F(k,D)

def fmt(x):
    k=ceil(x*D)
    return str(k//D)+'.'+str(k%D).zfill(18)
mass=F('2.974')
Q=mass+18
L=mass+45
half=F(1,2)
shells=Counter(9*sum(i*i for i in v) for v in product(range(-3,4),repeat=3) if 0<sum(i*i for i in v)<=9)
assert sum(shells.values())==122 and all(not (v%2) for v in shells.values())
@lru_cache(None)
def field(n):
    # Ordinary generating series for the radial moment divided by n!.
    p=[F(1)]+[F(0)]*n
    for k,m in shells.items():
        x=[comb(m//2+j-1,j)*(2/(mass+k))**j for j in range(n+1)]
        p=[sum(x[b]*p[j-b] for b in range(j+1)) for j in range(n+1)]
    return fac(n)*p[-1]
def zero(l):return F(fac(2*l),2**l*fac(l))/mass**l
def four(seq,n):
    t=[F(1)]+[F(0)]*n
    for _ in range(4):
        t=[sum(comb(i,j)*seq[j]*t[i-j] for j in range(i+1)) for i in range(n+1)]
    return t[n]
@lru_cache(None)
def peak(k,l):
    # Moments of sum of independent exponentials with different rates.
    a=[F(1)]+[F(0)]*l
    q=Q if k==6 else L
    for j in range(1,k+1):
        a=[sum(a[i-h]/(j*q)**h for h in range(i+1)) for i in range(l+1)]
    return a[l]*fac(l)
@lru_cache(None)
def block(k,z,j):
    if not j:return F(1)
    if k==0:
        if j<=2:
            mult=24 if j==1 else 2*3*(4*24+12*4)+6*(2*24+14*4)
            return mult/(48*L*Q*Q)**j
        seq=[fac(2*i)/(Q**2*L)**i for i in range(j+1)]
        return four(seq,j)*fac(j)/16**j
    if k==1:
        seq=[sum(comb(i,r)*fac(i+r)*fac(i-r)*(8/L)**(i-r)/Q**(i+r)/z**r
                 for r in range(i+1)) for i in range(j+1)]
        return 3*four(seq,j)/96**j
    assert k==2
    vals=[]
    for a in map(F,['1.5','2','2.5','3']):
        u=(1+a)*(1+1/a)
        v=2*(1+1/a)/z
        vals.append(sum(comb(j,l)*u**l*v**(j-l)*peak(12,l)*peak(6,j-l) for l in range(j+1))/384**j)
    return min(vals)
def bracket(fn,n,inv):
    if not n:return F(1)
    assert inv>0
    l=ceil(n/(2*inv))
    x=n*half-(l-1)*inv
    return up(fn(l),x)*up(fn(l-1),inv-x)
@lru_cache(None)
def factor(k,z,inv):
    v=bracket(lambda n:block(k,z,n),1,inv)
    if k==1:
        for j in range(ceil(1/(2*inv))+1,4):v=min(v,up(block(k,z,j),F(1,2*j)))
    return v
@lru_cache(None)
def table(e,r):
    tab=moments[e]
    if r in tab:return tab[r]
    lo=max(x for x in tab if x<r)
    hi=min(x for x in tab if x>r)
    return up(tab[lo],(hi-r)/(hi-lo))*up(tab[hi],(r-lo)/(hi-lo))
@lru_cache(None)
def radius(a,b,m,r):
    n=a+b+m
    budget=2*n/r
    h=min(budget,m)
    c=min(budget,m+b)
    z=F(1)
    if m:
        x=F(h,m)
        z=max(F(j,100) for j in range(100,251) if F(j,100)**x.denominator<=F(5,2)**x.numerator)
    v=up(F(1,18),h/2)*up(F(1,9),(c-h)/2)
    if n>c:
        t=F(a,n-c)
        v*=up(t,a*half)*up(1-t,(n-c-a)*half)
    if c:v*=up(min(table(e,r) for e in moments if e),c*half)
    if n>0:v*=up(table(0,r),(budget-c)*half)
    return z,v
@lru_cache(None)
def entry(i,j,a,b,g,w):
    n=i+j+a+b
    u=[k for k in (i,j) if k<3]
    costs=[]
    for r in map(F,[*range(2,15),F(24,5),F(120,19)]):
        if r<n:continue
        inv=1-n/r
        if inv==0 and (u or g or w):continue
        if g and inv<F(1,10):continue
        z,v=radius(a,b,i+j,r)
        v*=bracket(zero,g,inv)*up(F(1,2592)/z,F(2-len(u),2))
        if not u:
            costs.append(v*bracket(field,w,inv))
            continue
        for rate in ([F(1)] if not w else [F(2,3),F(4,5),half]):
            s=inv*rate/len(u)
            if s<F(1,24) or (w and inv*(1-rate)<F(1,42)):continue
            costs.append(v*bracket(field,w,inv*(1-rate))*prod(factor(k,z,s) for k in u))
    return min(costs)
def value(j):
    y=F(0)
    for k in range(j+1):
        for g,w in product(range(2*k+1),range(2*j-2*k+1)):
            a,b=2*k-g,2*j-2*k-w
            c=comb(j,k)*comb(2*k,g)*comb(2*j-2*k,w)*F('.115')**(j-k)
            y+=c*sum(entry(i,l,a,b,g,w) for i,l in product(range(4),repeat=2))
    return y
def main():
    v=[value(i) for i in range(3)]
    orig=json.loads((here.parent/'lag_early'/'weighted.json').read_bytes())
    for i,u in enumerate(v):
        assert abs(F(orig['weighted_moments'][i])-u)<F(1,10**12)
    gains=[]
    t=F('.012')
    A=F('30.41')
    for c in (F(),F('1/8'),F('1/2')):
        before=up(v[2]+2*(c+(A+4)*t)*v[1]+(c+(A+4)*t)**2*v[0],half)
        after=up(v[2]+2*(c+(A+4)*t)*v[1]+(c*c+2*c*A*t+A*(A+4)*t*t)*v[0],half)
        assert after<before
        row,=(r for r in orig['runs'] if r['l']==2 and F(r['c'])==c)
        assert abs(F(row['early'])-before)<F(1,10**12)
        gains.append(dict(c=str(c),root_upper=fmt(before),polynomial_upper=fmt(after)))
    return dict(weighted_moments_0_to_2=list(map(fmt,v)),l2=gains)
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
