"""Sparse invariance probes at the first positive frequency above 144."""
from prefix import low,F,ce,c,prod,p,here
from functools import cache,lru_cache
from itertools import combinations
from collections import Counter
from math import factorial, ceil
import sys,json
from time import perf_counter
g={bytes.fromhex(k):round(v*ce.T) for k,u,v in ce.read('density_adjoint4/g')}
xi0=list(low.xi)
low.xi=[x if low.q[i]-low.q[61]in(9,18,45)else F()for i,x in enumerate(xi0)]
@lru_cache(20000)
def K(h):return (c.rate(h)-1487*len(h))//4500
def freq(n,k):return F(1487*n,500)+9*k
def eig(h):return F(c.rate(h),500)
@lru_cache(20000)
def weight(h):
    return F(c.mul(h)*500**len(h),c.orbit(h)*prod(c.q[i]for i in h))
@cache
def b(h):
    lam=eig(h)
    if len(h)==2:return lam*c.S.lin
    if len(h)==4:return -lam
    assert len(h)==3
    return (lam*(lam-F('44.174'))-2*sum(low.q[i]**2 for i in h))/50
@cache
def zeta(h):return low.Z(h)
def source(h):
    assert len(h) in (6,7,8)
    R=P=F()
    for I,J in low.blocks(len(h)):
        u=bytes(h[i]for i in I)
        v=bytes(h[j]for j in J)
        mom=sum(c.w[i]for i in u)
        if len(h)==6 and len(I)==3 and mom in c.ix:
            a=c.ix[mom]; g4=g[c.canon(v+bytes([a]))]
            R-=eig(u)*g4/low.q[a]
            P+=zeta(c.canon(u+bytes([122-a])))*g4/low.q[a]
        if mom:continue
        u=c.canon(u)
        t=c.canon(v)
        R+=b(u)*g[t]
        P+=zeta(u)*g[t]
    fac=F(c.orbit(h),c.mul(h)*ce.T)
    return R*fac,(R+F('1.35')*P)*fac
def words(n,k):
    hit={c.canon(h+j)for h in g if len(h)==n-4 for i in g if len(i)==4 and K(i)+K(h)==k for j in ce.orbit(i)}
    if n==6:
        tri={c.canon(h[:i]+h[i+1:]) for h in g if len(h)==4 for i in range(4)}
        hit|={c.canon(h+j)for h in tri if K(h)<=k for j,x in c.replacement(-sum(c.w[i] for i in h),3)if K(j)+K(h)==k}
    return sorted(hit)
GRID=10**18
def vector(n,k):
    r=freq(n,k)
    b=2*((p.k1+p.ell1)*r-144*p.k1)
    src={h:source(h)for h in words(n,k)}
    for i,src0 in enumerate((p.A0,p.cam['hist'])):
        lower,upper=next(z[1:]for z in src0[str(n)]if z[0]==k)
        exact=sum(y[i]**2*weight(h)for h,y in src.items())
        assert lower<=exact*10**24<=upper,(n,k,i,float(exact),lower/1e24,upper/1e24)
    return {h:round(GRID*y[1]/b)for h,y in src.items()},src
def apply(z):
    n=len(next(iter(z)))
    out=Counter()
    for H,x in z.items():
        assert n==len(H)
        if not x:continue
        out[H]-=x*c.rate(H)*(c.B//500)
        for a,u in Counter(H).items():
            y=H.replace(bytes([a]),b'',1)
            for d in range(4):
                for j,v in Counter(bytes(y[i]for i in I)for I in combinations(range(n-1),d)).items():
                    r=y
                    for i in j:r=r.replace(bytes([i]),b'',1)
                    for e in range(1+min(3-d,1+d)):
                        for t,q in c.vertex(a,j,e):
                            if q:out[c.canon(r+t)]+=x*u*v*q
    return dict(out)
def upper(z,n):
    m={}
    for k in (2,3):
        total=F()
        for h,x in z.items():
            y=sum(ce.st.r.raising(c.rate(h),c.q[i],k)for i in h)
            total+=x*x*weight(h)*y
        m[n+k-1]=p.rt(total*factorial(n+k-1)/(factorial(n-1)*ce.st.r.G*GRID**2))
    return m
