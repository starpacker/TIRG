"""Gate consequences of each shell label. Fractions and integers only."""
from gauge_shells import *
import sys
from pathlib import Path
from functools import lru_cache
from math import prod
from hashlib import sha256

# Re-evaluate F at the linear common proposal under the shifted Gaussian.
@lru_cache(None)
def energy(tag):
    e=F(0)
    for indices in product((0,1),repeat=4):
        x0=[F(1-t) for t in indices]
        l=[1 if b else -F(9*i+1,1000) for i,b in zip(tag,indices)]
        yl=[a+b for a,b in zip(x0,l)]
        var=prod(F(1,500) if b else F(5,8+45*i) for i,b in zip(tag,indices))
        trap=prod(l)+sum(x0[j]*prod(l[i] for i in range(4) if i!=j) for j in range(4))/2
        dx=F(9*sum(tag)+4,2000)*(prod(x0)-prod(yl))
        e+=var*(trap+dx)**2/24
    return e
def build():
    gamma={r:1<<i for i,r in enumerate(set(rep(k) for k in modes if high(k)))}
    assert len(gamma)==12
    m={k:(sign(k),gamma.get(rep(k),0),sq(k)) for k in modes}
    pairs={}
    for a,b in product(modes,repeat=2):
        i,ai,ap=m[a];j,bj,bp=m[b]
        x=tuple(a[t]+b[t] for t in range(3))
        pairs.setdefault(x,[]).append((i^j,ai^bj,(ap,bp)))
    rows=Counter()
    for s,v in pairs.items():
        for a,t,p in v:
            for b,u,r in pairs[tuple(-i for i in s)]:
                if t!=u or a!=b:
                    rows[t!=u,a^b,tuple(sorted(p+r))]+=1
    w=Counter()
    for (g,k,tag),n in rows.items():w[g,k]+=n*energy(tag)
    legacy=sum(n for (g,k,t),n in rows.items() if g or char(V,k))
    assert legacy==393936
    print('ever odd, legacy odd ordered quartic components',sum(rows.values()),legacy)
    print('configuration digest',sha256(str(sorted(rows.items())).encode()).hexdigest())
    return dict(w)
def main():
    table=build()
    a=chars(table,lambda g,k:not g)
    b=chars(table,lambda g,k:g)
    def value(G):
        return b[0]+a[0]-sum(a[m] for m in G)/len(G)
    def gen(*els):
        m={0}
        for k in els:m|={r^k for r in m}
        return m
    print('Gaussian shifted variance of quartic comparison error')
    old=value(gen(T,V))
    for m in [(0,),(T,V),(A,B),(3,117),(T,V,W),tuple(range(256))]:
        w=value(gen(*m))
        print(str(m) if len(m)<8 else 'all',float(w),'fraction of old',float(w/old))
    # Include the projected drive and cubic components, then the untruncated
    # static parts of (3). Search for non-dominated groups on all three axes.
    table_f,table_c=gram()
    def vec(t):
        return chars(t,lambda g,k:g),chars(t,lambda g,k:k!=0)
    xf,yf=vec(table_f);xc,yc=vec(table_c)
    def mu(t,G):
        return sum(t[i] for i in G)/len(G)
    aa=F('.008');bb=F('.00175');s=sum((1-aa)**i for i in range(16))
    def score(G):
        f,c=mu(xf,G),mu(xc,G)
        d=xf[0]+xc[0]
        v=yf[0]+yc[0]-mu(yf,G)-mu(yc,G)
        return s*(f+c)+(16-s+aa*s/2)*d+((16-s)*bb/aa+bb*s/2)*v
    M=score(gen(T,V))
    seen=set();rows=[]
    for u,v in product(range(1,128),repeat=2):
        if u>=v:continue
        G=tuple(sorted(gen(u,v)))
        if G in seen:continue
        seen.add(G)
        rows.append((value(G)/old,score(G)/M,G))
    assert len(rows)==2667
    print('all 2667 groups, cost ratio to old, quartic then unclipped uniform local pilot, Pareto frontier')
    y=100
    for r,x,G in sorted(rows):
        if x>=y:continue
        y=x
        print(float(r),float(x),tuple(map(shells,G[1:])))
    print('eight-label T,V,W ratio',float(value(gen(T,V,W))/old),float(score(gen(T,V,W))/M))
if __name__=='__main__':
    assert __debug__
    main()
