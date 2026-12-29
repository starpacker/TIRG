"""D-B04 R2. Integer/rational spherical certificate. Standard library only. No path samples."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product, combinations
from math import isqrt, gcd
from collections import defaultdict

g2=F(3,2500)
zmax=F(109,5)
cq,cy=F(53,1000),F(33,5)
assert (F(1,18)-cq)*(9-cy)*4 > 81*g2/4
cost=(F(1,36)/cq+324*g2/cy)*(zmax/2+(F(419,100)+zmax)/16)/16+F(3,4)*zmax/48
assert cost<F(4,5)
print('Per-unit support cost / alpha',cost, float(cost))
U=10**24
pi_lo=F(3141592653589793238462,10**21)
pi_hi=pi_lo+F(1,10**21)

def atan_reciprocal_bounds(q):
    s=sum(F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(26))
    return s,s+F(1,53*q**53)
a0,a1=atan_reciprocal_bounds(5)
b0,b1=atan_reciprocal_bounds(239)
assert pi_lo < 16*a0-4*b1 < 16*a1-4*b0 < pi_hi

def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def mul(x,t):return tuple(a*t for a in x)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def cross(x,y):
    a,b,c=x
    d,e,f=y
    return b*f-c*e,c*d-a*f,a*e-b*d
def ray(x):
    m=gcd(*x)
    return tuple(a//m for a in x)
def clip(poly,h):
    out=[]
    for x,y in zip(poly,poly[1:]+poly[:1]):
        a,b=dot(h,x),dot(h,y)
        if a>=0: out.append(x)
        if a*b<0: out.append(ray(add(mul(x,abs(b)),mul(y,abs(a)))))
    return out
def cells(modes):
    init=[(1,0,0),(1,1,0),(1,1,1)]
    parts=[init]
    for h in sorted(set(ray(sub(x,y)) for x,y in combinations(sorted(modes),2))):
        if min(dot(h,x) for x in init)>=0 or max(dot(h,x) for x in init)<=0:continue
        nxt=[]
        for p in parts:
            if min(dot(h,x) for x in p)<0<max(dot(h,x) for x in p):
                nxt += [clip(p,h),clip(p,mul(h,-1))]
            else:nxt.append(p)
        parts=nxt
    return parts
@lru_cache(None)
def area_edge(x,y):
    t=cross(x,y)
    c,d=dot(t,t),dot(x,y)
    H=c+d*d
    assert d>0 and 0<c and 3*c<=2*H
    a=d*U//H
    tot=a
    m=0
    while a:
        m+=1
        a=a*2*m*c//((2*m+1)*H)
        tot+=a
    return t,tot,tot+3*(m+1)
def area(p):
    low=[0,0,0]
    high=[0,0,0]
    for x,y in zip(p,p[1:]+p[:1]):
        t,l,h=area_edge(x,y)
        for i in range(3):
            low[i]+=min(t[i]*l,t[i]*h)
            high[i]+=max(t[i]*l,t[i]*h)
    return low,high
def proj_area(ar,v):
    l,h=ar
    lower=sum(min(t*a,t*b) for a,b,t in zip(l,h,v))
    upper=sum(max(t*a,t*b) for a,b,t in zip(l,h,v))
    assert 0<lower<=upper
    return lower,upper
def charges(j,k):
    pairs=defaultdict(list)
    for perm in permutations(range(3)):
        for signs in product((-1,1),repeat=3):
            def act(v):return tuple(v[p]*s for p,s in zip(perm,signs))
            x,y=act(j),act(k)
            pairs[add(x,y)].append((x,y))
    return pairs
def sums(j,k):
    pairs=charges(j,k)
    m=len(pairs)
    mult=48//m
    modes=set(pairs)
    for p in pairs.values():
        assert len(p)==mult
        for x,y in p:modes.update([x,y])
    parts=cells(modes)
    stats=defaultdict(lambda:[0,0])
    for p in parts:
        a=area(p)
        center=tuple(map(sum,zip(*p)))
        ascending=sorted(modes,key=lambda x:dot(center,x))
        inside=set()
        for x,y in zip(ascending,ascending[1:]):
            inside.add(x)
            assert dot(center,x)<dot(center,y)
            dtuple=tuple(sorted(sum(int(u in inside)-int(v in inside) for u,v in pairs[r]) for r in inside if r in pairs))
            if not any(dtuple):continue
            l,h=proj_area(a,sub(y,x))
            stats[dtuple][0]+=l
            stats[dtuple][1]+=h
    pos=neg=nuc=trace_lo=trace_hi=F(0)
    for D,(a,b) in sorted(stats.items()):
        n=len(D)
        t=sum(D)
        q=sum(x*x for x in D)
        lo=F(a*48,2*U*m)/pi_hi
        hi=F(b*48,2*U*m)/pi_lo
        root=F(isqrt(n*q*U*U),U)
        edge=root+F(1,U)
        ell=max(F(0),(t+root)/(2*mult))
        eneg=(edge-t)/(2*mult)
        r=n
        if ell>0:
            # sum |positive unit eigenvector entries| squared
            l,h=root/n,edge/n
            num=sum(max(abs(x+l),abs(x+h)) for x in D)**2
            den=2*q+2*min(t*l,t*h)
            assert den>0
            r=min(F(n),num/den)
        p=ell*lo/(F(5,4)+F(4,5)*r)
        qneg=eneg*hi
        pos+=p
        neg+=qneg
        trace_lo+=min(lo*t,hi*t)/mult
        trace_hi+=max(lo*t,hi*t)/mult
        nuc+=edge*hi/mult
    expected_lo=F(isqrt(dot(j,j)*U**2)-isqrt(dot(k,k)*U**2)-1,U)
    expected_hi=expected_lo+F(2,U)
    assert trace_hi>=expected_lo and trace_lo<=expected_hi and trace_hi-trace_lo<F(1,10**13)
    assert 2*isqrt(dot(add(j,k),add(j,k))*U**2)+isqrt(dot(j,j)*U**2)+3<12*U
    print('route',j,k,'orbit',m,'cells',len(parts),'nonzero patterns',len(stats))
    print('nuclear upper',float(nuc),'positive lower',float(pos),'negative upper',float(neg),'net lower',float(pos-neg))
    print('net lower times 1e6 rounded down',int((pos-neg)*10**6//1))
    return pos-neg
a,b,c,d=(1,0,0),(1,1,0),(1,2,0),(2,2,0)

for j,k,lb in [(d,b,15678),(c,a,7815),(c,(-1,0,0),1077)]:
    assert sums(j,k)>F(lb,10**5)
print('PASS exact geometry + score constants. Conditional covariance orbit only. No camera KL or Gate conclusion.')
