"""Signed static orbit, joint shell constraints and exact Gaussian phase moments."""
from pathlib import Path
from fractions import Fraction as F
from math import factorial as fac,prod,comb,ceil
from itertools import product
from functools import lru_cache
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.scalar.check import up,q,R,H,out,u0
from goal03_dynamic.zero_static.check import orbit

def load(path):
    tab=json.loads((here.parent/path).read_bytes())['bounds']
    return {F(k):F(v['cost']) for k,v in tab.items()}

frac=load('force_cv/costs.json')
rank=load('channel/rates.json')
orders=sorted({F(2),*rank,*frac})
K=(9,18,45)
A,D,C=q[1:]


@lru_cache(None)
def costs(r):
    S=min([R[r]] if r in R else
          [up(R[int(r)//2*2],(int(r)//2*2+2-r)/2)*up(R[int(r)//2*2+2],(r-int(r)//2*2)/2)])
    if r in rank:
        S=min(S,rank[r])
    options=[]
    if r in H:
        options.append((H[r],F()))
    if r in frac:
        options.append((frac[r],F('.1')))
    if r in rank:
        options.append((rank[r],F(1)))
    B,e=min(options)
    return S,B,e


def exponent(i):
    return prod(range(1,2*i,2))


@lru_cache(None)
def pair(n,mixed):
    def raw(k):
        return fac(k)**2 if mixed else fac(2*k)
    return sum(comb(n,k)*raw(k)*raw(n-k) for k in range(n+1))


@lru_cache(None)
def inc(a,b,c,mixed):
    # Three incidence sums L_i, two independent edge variables per unordered axis pair.
    v=0
    for i in range(a+1):
        for j in range(b+1):
            for k in range(c+1):
                v+=comb(a,i)*comb(b,j)*comb(c,k)*pair(i+j,mixed)*pair(a-i+k,mixed)*pair(b-j+c-k,mixed)
    return v


@lru_cache(None)
def star(n,mixed=False):
    # Moments of sum_i Exp_i L_i. Unit-rate exponential and wave-number scales removed.
    return fac(n)*sum(inc(*sorted((a,b,n-a-b)),mixed)
                      for a in range(n+1) for b in range(n-a+1))


def summed(n,raw):
    v=[1]+[0]*n
    for _ in range(6):
        v=[sum(comb(i,k)*raw(k)*v[i-k] for k in range(i+1)) for i in range(n+1)]
    return v[n]


@lru_cache(None)
def coef(w,n):
    # E C_w^(2n) before the binomial for pulling one d leg.
    if w=='000':return F(exponent(n)*star(n))/(288*A*D**2*C)**n
    if w=='100':return F(star(n))/(288*D**2*C)**n
    if w=='010':return F(star(n,True))/(288*A*D*C)**n
    if w=='001':return F(star(n))/(288*A*D**2)**n
    if w=='101':return F(3*inc(n,0,0,False))/(24**2*D**2)**n
    if w=='110':return F(summed(n,lambda k:fac(k)*fac(k+1)))/(24**2*D*C)**n
    if w=='011':return F(6*fac(n)*fac(n+1))/(24**2*A*D)**n
    if w=='020':return F(6*fac(n)*fac(n+1))/(24**2*A*C)**n
    if w=='111':
        return fac(n)*sum(F((-1)**(i-1)*comb(6,i),i**n) for i in range(1,7))/(24**2*2*D)**n
    if w=='120':return F(6*fac(n+1))/(24**2*2*C)**n
    if w=='021':return F(3*fac(n+1))/(24**2*2*A)**n
    assert w=='121'
    return F(1,48**(2*n))


@lru_cache(None)
def gn(w,i,d):
    if not d:
        assert i==6 and w=='121'
        return F(1,48)
    def norm(f,p):
        if p<=2:
            return up(f(1),F(1,2))
        a=int(p/2)
        t=p/2-a
        return up(f(a),(1-t)/p)*up(f(a+1),t/p)
    z=norm(lambda n:F(exponent(n))/q[0]**n,(6-i)/d) if i!=6 else F(1)
    return z**(6-i)*norm(lambda n:coef(w,n),1/d)


def calc(indices,r,y):
    i,*w=indices
    m=sum(indices)
    j=sum(w)
    S,B,e=costs(r)
    inv=1-F(m)/r
    base=comb(6,i)*comb(2,w[1])*gn(''.join(map(str,w)),i,inv)
    if j==0:
        if r==2:S=min(u0**2,S)
        return base*up(S,F(m)/r),[F()]*3
    h=min(F(j),2*m/r)
    p=[h*l/(2*j) for l in w]
    val=base*prod(up(F(l,j),F(l,2)-h*l/(2*j)) for l in w)
    val*=prod(up(B*a/(k+e),b) for k,b,a in zip(K,p,y))
    val*=up(S,F(m)/r-h/2)
    if m!=h:
        val*=up((j-h)/(m-h),(j-h)/2)*up(F(i)/(m-h),F(i,2))
    return val,p


def affine(y):
    rows={}
    raw={}
    for x in product(range(7),range(2),range(3),range(2)):
        m=sum(x)
        if not m:continue
        candidates=[]
        for r in orders:
            if r<m or (r==m and m!=10):continue
            if m!=10 and (1-F(m)/r)<F(1,20):continue
            value,p=calc(x,r,y[r])
            candidates.append((value,p,r))
        value,p,r=min(candidates)
        if r not in raw:raw[r]=[F()]*4
        raw[r][0]+=value*(1-sum(p))
        for j,exp in enumerate(p):
            raw[r][j+1]+=value*exp/y[r][j]
        rows[''.join(map(str,x))]=dict(r=str(r),at_support=out(value))
    return raw,rows


def report():
    assert __debug__ and orbit()==24
    y={r:(F('.28'),F('.52'),F('.20')) for r in orders}
    raw,rows=affine(y)
    total=sum(b+max(m) for b,*m in raw.values())
    assert total<F('.0227')
    return dict(abs_upper=out(total),anchor={str(r):list(map(str,t)) for r,t in y.items()},
                blocks={str(r):list(map(out,block)) for r,block in raw.items()},terms=rows)


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
