"""Deterministic rational certificate of the stopped exposure chaos tail.
Only the existing protected grids are used. No new auxiliary fields or draws.
"""
from math import factorial as fac,comb,ceil,isqrt
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(root/'goal03r4_next/memory_response'))
from contrast import knots
frozen={
 2:'.999746 .029695',
 4:'1.000405 .031641 .002916',
 6:'1.003476 .034375 .003699 .000859'}
upper={p:list(map(F,v.split()))for p,v in frozen.items()}
last=54
T=F('.275')
lam=F('.749518')
old=F('.011101806')
unit=10**38
def rootup(x,k):
    assert x>=0 and k in (1,2,3)
    if k==1:return x
    m=ceil(x*unit**k)
    if k==2:y=isqrt(m)
    else:
        y=1<<((m.bit_length()+2)//3)
        while True:
            z=(2*y+m//(y*y))//3
            if z>=y:break
            y=z
    assert y**k<=m<(y+1)**k
    return F(y+(y**k<m),unit)
def fmt(x,up=True,digits=17):
    y=ceil(x*10**digits)if up else x*10**digits//1
    return f'{y//10**digits}.{y%10**digits:0{digits}d}'
# Monomial (l,n,m,r) represents exp(l S-n t/2)·t^m S^r.
def tail(odd,K):
    R={(1,1,0,0):F(1,2),(-1,1,0,0):F(-1 if odd else 1,2)}
    for j in range(int(odd),K+1,2):
        for i in range(j//2+1):
            R[0,0,i,j-2*i]=-F((-1)**i,2**i*fac(i)*fac(j-2*i))
    return R
def product(A,B):
    D=defaultdict(F)
    for x,p in A.items():
        for y,q in B.items():
            t=tuple(a+b for a,b in zip(x,y))
            D[t]+=p*q
    return {k:v for k,v in D.items()if v}
def series(A):
    b=defaultdict(F)
    for (l,n,m,r),p in A.items():
        for i in range(r//2+1):
            b[l*l-n,m+r-i]+=p*F(fac(r)*l**(r-2*i),fac(r-2*i)*fac(i)*2**i)
    c=[F(0)]*(last+1)
    for (rate,k),p in b.items():
        if p:
            u=p
            for j in range(k,last+1):
                c[j]+=u
                u*=F(rate,2*(j-k+1))
    return c
@lru_cache(None)
def moment(K,p):
    y=tail(True,K-1)
    z=tail(False,K-2)
    L=[F(0)]*(last+1)
    v=F()
    m=p*(p-1)//2
    for j,t in enumerate(upper[p]):
        a={(0,0,0,0):F(1)}
        for k in range(p):a=product(a,z if k<2*j else y)
        c=series(a)
        assert all(0<=u<=F(m**i,fac(i))for i,u in enumerate(c))
        assert not any(c[:(p*(K+1)-2*j)//2])
        w=t*comb(p,2*j)
        L=[u+w*x for u,x in zip(L,c)]
        v+=w
    top=v*F(m**(last+1),fac(last+1))/(1-F(m,last+2)*T)
    return [ceil(x*unit)for x in L+[top]]
def horner(c,t):
    v=0
    for x in reversed(c):
        v=x+(v*t.numerator+t.denominator-1)//t.denominator
    return F(v,unit)
def direct(t,K):
    # Remainder beyond the retained K (even), K-1 (odd) at deterministic time t.
    a=F(0)
    b=F(0)
    for j in range(K,50):
        if j%2==0 and j>K:a+=t**j/fac(j)
        if j%2:b+=t**j/fac(j)
    rem=t**50/fac(50)/(1-T/51)
    return a+rem,b+rem
def weighted_grid():
    d={x/2:r for x,r in knots()if x<=2*T}
    for k in range(120):d.setdefault(F(k,2000),F(1))
    v=sorted(d.items())
    assert v[0]==(0,1)and v[-1][0]==T and all(p>=q>0 for (_,p),(_,q) in zip(v,v[1:]))
    return v
def trial(grid,K):
    prior=F()
    total=F()
    cuts={}
    nchoice=defaultdict(int)
    for (l,p),(r,_)in zip(grid,grid[1:]):
        options=[]
        for k in (1,2,3):
            m=horner(moment(K,2*k),r)
            y=rootup(m/p,k)
            slope=max(prior,F(k-1,k)*y)
            intercept=m/(k*y**(k-1))
            options.append((intercept+slope*p,slope,k))
        cost,prior,k=min(options)
        nchoice[int(k)]+=1
        total+=F(ceil((r-l)*cost*unit),unit)
        if r>=F('.045'):cuts[r]=total
    A,B=direct(T,K)
    e2,o2=upper[2]
    def candidate(t,v):
        a,b=direct(t,K)
        s=e2*a+o2*b
        # Total projected odd residual after retaining the original T4 starting error.
        # The old spectral certificate pays both propagated x and the conditional start.
        early=rootup(2*e2*(a/T)**2+o2*b*b/T,2)
        inc=s+total-v+2*rootup(lam,2)*old*(early+rootup(total-v,2))
        return rootup(old**2+inc/lam,2),t
    val,t=min(candidate(t,v)for t,v in cuts.items())
    # Original bound in memory_response/CONTRAST.md using display precision.
    exp=sum(F('.094')**j/fac(j)for j in range(32))+2*F('.094')**32/fac(32)
    goal=F('.002343757453728')
    target=rootup((goal-F('.00004552300'))/(2*exp),2)-F(1,unit)-val
    assert 2*exp*(val+target)**2+F('.00004552300')<goal
    return dict(full_clock=fmt(rootup(A*e2+B*o2,2)),stopped=fmt(rootup(total,2)),
         degrees={str(k):nchoice[k]for k in (1,2,3)},joint=fmt(val),split=fmt(t),
         remaining=fmt(target,False))
def run():
    assert __debug__
    mfile=root/'goal03r4_next/memory_response'
    prices=[int(x.split()[1]) for x in (mfile/'prices.tsv').read_text().splitlines()]
    assert F(prices[2],10**6)==lam
    assert 'odd grid 8192 upper [0.011101805' in (mfile/'verify.txt').read_text()
    assert ' '.join(frozen.values()) in (root/'goal03r4_next/tangent_source/current.py').read_text(encoding='utf-8')
    g=weighted_grid()
    results={str(k):trial(g,k)for k in (2,4,6)}
    return dict(ncells=len(g)-1,pairs=results)
if __name__=='__main__':
    path=here/'checked.json'
    d=run()
    print(json.dumps(d,indent=1))
    if '--store'in sys.argv:
        with path.open('x')as fp:json.dump(d,fp,indent=1);fp.write('\n')
    else:assert json.loads(path.read_bytes())==d
