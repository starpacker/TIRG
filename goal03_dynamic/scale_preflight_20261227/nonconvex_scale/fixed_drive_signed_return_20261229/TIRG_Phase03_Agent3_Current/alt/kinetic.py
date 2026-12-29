"""Core algebra from 6306f2e, path/bound.py and gap/score_inputs.py, with rate bands."""
"""Rational Gaussian moment bounds for the *true* score estimates. Python 3.10+."""
from math import comb,factorial
from itertools import product
from collections import Counter
from fractions import Fraction as F
def dot(a,b):return 9*sum(i*j for i,j in zip(a,b))
modes={v for v in product(range(-3,4),repeat=3) if dot(v,v)<=81}
rho=F(9526,1000)
score=F(141,10)
def rootup(v,p):
    assert v>=0
    k=10**7
    a,b=0,k
    while b**p<v*k**p:b*=2
    while a+1<b:
        c=(a+b)//2
        if c**p>=v*k**p:b=c
        else:a=c
    return F(b,k)
from collections import defaultdict
from functools import lru_cache
from math import prod
def root(y,n=2):return rootup(y,n)
def up(y):
    return F(-(-y*10**9//1),10**9)
def add(a,b):return a[0]+b[0],a[1]+b[1],a[2]+b[2]
def neg(a):return tuple(-i for i in a)
def ff(n,k):return factorial(n)//factorial(n-k)
o=(0,0,0)
q={i:F(5,2)+dot(i,i) for i in modes}
S=sum(1/v for v in q.values())
delta=S/2-F(3,2)
V0=abs(sum((dot(i,i)-21)/q[i] for i in modes)-42)
# W3 splits as a rank-one matrix for each total charge.
def conv(x,y):
    z=defaultdict(F)
    for i,a in x.items():
        for j,b in y.items():z[add(i,j)]+=a*b
    return z
s={i:1/x for i,x in q.items()}
powers=[{o:F(1)},s,conv(s,s)]
# parity symmetry allows summing positive charges on the input legs
def get3():
    for r in range(4):
        if r==3:
            t=sum(v*powers[2][neg(add(i,j))]/q[j] for i,v in q.items() for j in modes)
        elif r==0:
            t=max(v*sum(s[j]*powers[2][add(i,neg(j))] for j in modes) for i,v in q.items())
        else:
            t=max(z*sum(q[i]*powers[r].get(add(x,neg(i)),0) for i in modes)
                  for x,z in powers[3-r].items())
        yield root(t)/6
def get2():
    a=defaultdict(F);b=defaultdict(F);c=F(0)
    for i in modes:
        for j in modes:
            k=add(i,j)
            if k not in modes:continue
            v=(dot(i,j)+21)**2*q[k]/(q[i]*q[j])
            a[k]+=v;b[i]+=v;c+=v
    return [root(max(a.values())),root(max(b.values())),root(c)]
t3=list(get3());t2=get2()
print('vertices',*[float(t) for t in t3+t2])
a=(1,0,0);b=(-1,-1,0);c=(1,2,0)
# Exact first-step norms for a single leg, then factor remaining legs.
@lru_cache(None)
def one(k):
    U=sum(s[j]*powers[2][add(k,neg(j))] for j in modes)/6
    W=2*sum((dot(j,l)+21)**2*s[j]*s[l] for j in modes if (l:=add(k,neg(j))) in modes)
    return root(U),root(W)
def leg_norm(legs):
    return root(prod(factorial(t) for t in Counter(legs).values())*prod(s[i] for i in legs))
def source(legs,omega):
    n=len(legs);d=defaultdict(F)
    d[n,0]=abs(omega-sum(q[i]+delta for i in legs))*leg_norm(legs)
    for k in legs:
        y=list(legs);y.remove(k)
        for j,v in enumerate(one(k)):
            u={3-j:v}
            for l in y:
                w=defaultdict(F)
                for m,z in u.items():
                    w[m+1]+=root((m+1)*s[l])*z
                    if m:w[m-1]+=root(m*s[l])*z
                u=w
            for m,z in u.items():d[m,j]+=z
    return d
@lru_cache(None)
def product_cap(legs,n):
    # Total Holder power two shared between initial product and output chaos.
    # Complex Gaussian chaos uses the same hypercontractivity by Minkowski.
    r=Counter(legs)
    return min(root(F(prod(factorial(p*b) for b in r.values()))*rho,2*p)
                *root(prod(s[l] for l in legs))*root(rho**(p-1),2*p)
                *root(F(p+1,p-1)**n) for p in range(2,30))
def timeprice(T):
    V4=186
    m=root(3*T/2)*V4
    # K = int M dM
    k=root(3*T*T/8)*V4**2
    return [root(608**2+(F(43)*m+k)**2),root(score**2+T/2*V4**2),F(1)]
def expup(x):
    assert 0<=x<=4
    return sum(x**n/factorial(n)for n in range(32))+2*x**32/factorial(32)

# Improved actual s and nu from ../dual, using the full residual in ../core.
p2sd=root(F(125**2+177**2+172**2))
assert root(F(76)+root(F(".09441"))*p2sd)+F("1.365")<score
s54=root(rho,4)*(root(F(76**2+125**2+177**2+172**2),4)
     +sum(root(F(3**n))*F(d,1000) for n,d in [(1,11),(3,289),(5,53)]))
assert sum(F(11,10)**i/factorial(i) for i in range(20))>3
assert s54+F(".454")+F("1.284")*(expup(F("3.63"))-1)/F("6.6")<43
