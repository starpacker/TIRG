"""Charged Krylov factors in Wick blocks, exact rational enclosures."""
from kinetic import *
import sys
from pathlib import Path
from collections import defaultdict
import os
score4=43
force4=186
GR=defaultdict(dict)
for line in Path(os.environ.get("GRAM","mom.txt")).read_text().splitlines()[1:]:
    arm,j,n,E,*v=line.split()
    # C++ outward rounding, including decimal conversion.
    xs=[F(x) for x in v]
    assert len(xs)==56
    GR[int(arm)][int(j),int(n),int(E)]=list(zip(xs[::2],xs[1::2]))

def upper(x):
    return F(-(-x*10**35//1),10**35)

def gram(c,vals):
    s=0;t=0
    for i in range(7):
        for j in range(i+1):
            b=c[i]*c[j]*(1 if i==j else 2)
            if b:s+=b*vals[t][b>0]
            t+=1
    assert s>=0
    return upper(s)
def prefix(first,last,w,total):
    a=1
    b=[0]*5
    c=[0]*5
    y=0
    for d in w:
        c=[(d-last)*v+t for v,t in zip(c,b)]
        b=[a+(d-120)*b[0]]+[(d-120)*b[i]-100*b[i-1] for i in range(1,5)]
        y=(d-last)*y+a
        a*=d-first
    return [a if total else 0,y if total else 0]+c

@lru_cache(None)
def blocks(arm,w,total):
    sums=defaultdict(F)
    d0=F(95 if arm==0 else 105,2)
    for (j,n,E),v in GR[arm].items():
        vals=prefix(d0,F(5*n,2)+9*E,w,total)
        sums[j,n]+=gram(vals,v)
    return {k:root(v) for k,v in sums.items() if v>0}

@lru_cache(None)
def jumps(n):
    ret=defaultdict(F)
    ret[n,0]+=n*delta
    if n>1:ret[n-2,0]+=root(n*(n-1)*123)*delta
    ret[n-1,1]+=V0*root(n*q[o])
    for d,V in [(2,t2),(3,t3)]:
        for r in range(min(n,d+1)):
            l=n+d-1-2*r
            if l>0:ret[l,3-d]+=V[r]*comb(d,r)*root(ff(n,r+1)*ff(l,d-r))
    return {k:v for k,v in ret.items() if k[0]>0}

@lru_cache(None)
def diag(n,ws):
    if n==1:return abs(prod(w-q[c] for w in ws))
    return max(abs(prod(w-F(5*n,2)-9*E for w in ws)) for E in range(3,9*n+1,2))
def bounds(arm,w):
    totals=defaultdict(F)
    for t in range(2,len(w)+1):
        p=blocks(arm,w[:t],t==len(w))
        for (j,n),h in p.items():
            for (i,k),x in rest(j,n,w[t:]).items():
                totals[i,k]+=h*x
    return totals
@lru_cache(None)
def rest(j,n,w):
    if not w:return {(j,n):1}
    m=defaultdict(F)
    for (l,d),v in jumps(n).items():
        if j+d>2:continue
        for k in range(1,len(w)+1):
            val=v*diag(l,w[1:k])
            for s,b in rest(j+d,l,w[k:]).items():m[s]+=val*b
    return {k:upper(v) for k,v in m.items()}

@lru_cache(None)
def ymoment(legs,p):
    def moment(r):
        return prod(factorial(r*n//2) for n in Counter(legs).values())*prod(s[i] for i in legs)**(r//2)
    v=moment(p)
    return root(min(v*rho,v+root(F(9441,100000)*(moment(2*p)-v**2))),p)

def eucl(p):
    return root(sum(v**2 for v in p.values()))
def charged(legs,p):
    for i in legs:
        y=defaultdict(F)
        for n,v in p.items():
            if n:y[n-1]+=root(n*s[i])*v
            y[n+1]+=root((n+1)*s[i])*v
        p=y
    return eucl(p)
@lru_cache(None)
def endpoint(legs,m):
    return root(prod(factorial(m*t) for t in Counter(legs).values()),2*m)*root(prod(s[i] for i in legs))
@lru_cache(None)
def ledger(arm,w,j):
    legs=(a,b,b) if arm==0 else (c,)
    p={n:x for (l,n),x in bounds(arm,w).items() if l==j}
    def hc(m):
        return root(sum(x*x*F(m+1,m-1)**n for n,x in p.items()))*endpoint(legs,m)
    raw=min(hc(m) for m in range(2,38))
    direct=raw*root(rho)
    if j<2:return direct,eucl(p)
    # Reverse the passive propagator. Only the equal-rank Gaussian term survives.
    stat=leg_norm(legs)*p.get(len(legs),0)+root(F(".09441"))*min(raw,charged(legs,p))
    # WY has opposite charge to the terminal arm, hence its norm agrees.
    defect=eucl({n:x for (l,n),x in blocks(1-arm,(sum(q[i] for i in legs),),True).items() if not l})
    return root(rho)*ymoment(legs,2)*eucl(p),stat,rho*defect*eucl(p)
def price(arm,w,T):
    legs=(a,b,b) if arm==0 else (c,)
    c0,c1,_=timeprice(T)
    u0=c0*ledger(arm,w,0)[0]
    full,x=ledger(arm,w,1)
    u1=min(full*c1,root(rho)*x*ymoment(legs,4)*root(score4**2+force4**2*T/2))
    full,stat,rem=ledger(arm,w,2)
    u2=min(full,stat+rem*T)
    return [u0,u1,u2]
def expint(x):
    assert abs(x)<=2
    lo=sum(x**n/factorial(n) for n in range(32))
    if x>=0:return lo,lo+2*x**32/factorial(32)
    return lo,lo+x**32/factorial(32)
def peano(h,w,j):
    # j=2 bounds -f'', j=1 bounds f'. Handles mixed signs as well.
    v={k:expint(-h*k) for k in w}
    lo=hi=0
    for k,(a,b) in v.items():
        t=p=F(k**j,prod(w))
        for m,(x,y) in v.items():
            if m==k:continue
            assert (a-y)*(b-x)>0
            z=[(1-i)/(r-u) for i in(x,y) for r in(a,b) for u in(x,y)]
            z=[l*r for l in(t,p) for r in (min(z),max(z))]
            t,p=min(z),max(z)
        lo+=t;hi+=p
    assert lo<hi and 0<(-1)**(len(w)+1)*lo and 0<(-1)**(len(w)+1)*hi
    return lo,hi
def report(w,h):
    by=[price(arm,w,4*h)for arm in(0,1)]
    bill=sum(map(sum,by))
    print('h',float(h),'P',w)
    print('G,F contributions, 1e9 units',*[tuple(round(float(x/10**9),8)for x in row) for row in by])
    ans={}
    for j in (1,2):
        k=peano(h,w,j)[1]
        ans[j]=bill*k
        print('K',j,format(float(k),'.12g'),'bill*K',format(float(ans[j]),'.12g'))
    return ans
w=(47,138,54,267,142)
if __name__=='__main__':
    assert report(w,F('.0002812'))[2]<F('1.9984')
    for h,lower in zip([75,80,85,90,95,100,105],[8374,11084,14439,18548,23529,29512,36643]):
        assert report(w,F(h,100000))[1]<F(lower,10**6)
    print("PASS curvature and conditional slope tests")
    report(w,F('.004'))
    mix=(F(105,2),F(95,2),F(-105,2),F(-95,2),120)
    k1,k2=[peano(F('.004'),mix,j)[1]for j in (1,2)]
    assert k1<F('5.97930e-11') and 30669000*k2<F('1.999')
    print('mixed K1,K2 and required max',float(k1),float(k2),float(F('1.999')/k2))
