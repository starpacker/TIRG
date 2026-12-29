"""Full, unprojected weak coefficient time bound. Rational, upward rounded."""
import sys
sys.path.insert(0,str(__import__('pathlib').Path(__file__).resolve().parent.parent/'gap'))
from score_inputs import *
from collections import defaultdict
from functools import lru_cache
from math import prod
def root(y,n=2):return rootup(y,n)
def up(y):
    return F(-(-y*10**9//1),10**9)
def add(a,b):return tuple(i+j for i,j in zip(a,b))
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
# Track only the norm of each chaos, and the number of B insertions.
@lru_cache(None)
def step(n,omega,ou=True):
    ret=defaultdict(F)
    if ou:ret[n,0]+=max(abs(omega-n*F(167,2)),abs(omega-(n*F(5,2)+27)))
    ret[n,0]+=n*delta
    if n>=2:ret[n-2,0]+=root(123*ff(n,2))*delta
    ret[n-1,1]+=V0*root(n*q[o])
    for d,V in [(2,t2),(3,t3)]:
        for r in range(min(n,d+1)):
            m=n+d-1-2*r
            ret[m,3-d]+=V[r]*comb(d,r)*root(ff(n,r+1)*ff(m,d-r))
    return ret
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
@lru_cache(None)
def caps(omega,d=5):
    out=[0,0,0]
    for x,y in [((c,),(a,b,b)),((a,b,b),(c,))]:
        z=source(x,omega)
        for it in range(1,d):
            Z=defaultdict(F)
            for (n,j),val in z.items():
                if n==0:continue
                for (m,k),v in step(n,omega).items():
                    if k+j<=2:Z[m,j+k]+=up(val*v)
            z=Z
        for (n,j),val in z.items():
            out[j]+=up(val*product_cap(y,n))
    return out
# True passive law O(1) derivative norms
def timeprice(T):
    V4=186
    m=root(3*T/2)*V4
    # K = int M dM
    k=root(3*T*T/8)*V4**2
    return [root(1232**2+(F(57)*m+k)**2),root(score**2+T/2*V4**2),F(1)]
def cost(h,w,d=5):
    return sum(x*y for x,y in zip(caps(w,d),timeprice(4*h)))
def expup(x):
    assert 0<=x<=4
    return sum(x**n/factorial(n)for n in range(32))+2*x**32/factorial(32)
def err(h,w):
    r=h*w
    # nonnegative Peano kernel integral without exp(r x)
    return cost(h,w)*h**3*(F(5,6)+F(2,5)*r)*expup(4*r)
if __name__=='__main__':
    for w in [0,48,52,100,150,180,200,220,250]:
        h=F(1,250)
        print('omega',w, 'coefficients',*[float(z) for z in caps(w)])
        print('5th derivative',float(cost(h,w)),'actual h remainder',float(err(h,w)))
        a0=0;a1=4000000
        while a1-a0>1:
            t=(a0+a1)//2
            if err(F(t,10**9),w)<F(1999,1000):a0=t
            else:a1=t
        print('radius',a0,'*1e-9')
    assert err(F(428,10**7),150)<F(1999,1000)
    print('PASS all four-lag simultaneous zeros excluded for 0<h<=0.0000428')
