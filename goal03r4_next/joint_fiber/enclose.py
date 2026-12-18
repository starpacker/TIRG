"""Rigorous 3D separation by convex interpolation on boxes. No statistical inputs."""
from functools import lru_cache as cache
from collections import Counter
from itertools import product
from fractions import Fraction as Q
from mpmath import iv
import math,sys
iv.dps=42
R=iv.mpf
e=iv.exp
log=iv.log
sqrt=iv.sqrt
L=1/(e(R('1.37'))-1)
A=1+L
t=R('1.74')
f=L*(e(t)+e(-t))/2
V=sqrt(1+2*L+f*f)-f
N=1<<20
S=10**18
def down(v):
    x=int((v*S).a)-1
    assert R(x)/S<v
    return x
def up(v):return -down(-v)
def minv(a,b):return (a+b-abs(a-b))/2
def maxv(a,b):return (a+b+abs(a-b))/2
def phi(x):return ((1+x)*log(1+x)+(1-x)*log(1-x))/2
def odd(x):return log(1+x)-log(1-x)
D0=R('3.266')
d=R('3.24')
b=R('4.58')
tau=R('.30')
omega=R('.95')
limit=R('1.65')
c=R('4.10')
ec=e(c)
se=(ec-1/ec)/2
ce=(ec+1/ec)/2
cp=up(c+se)
cm=down(ce-1)
elo,ehi=down(ec),up(ec)
def small():
    x=R('.25');k=x*odd(x)/phi(x)
    r=R('.1')
    assert R('.2')/R('.9')<x
    assert k<b and k*phi(r)/(r*r)<d*(1+2*L)/(2*A)
    print('small cell K/phi',k.b)
@cache(None)
def logs(n):
    assert n>0
    v=log(R(n)/N)
    return down(v),up(v)
@cache(None)
def edge(a,b,m,n):
    # Upper integer for S*N^2 * (p+q)*Phi_c((p-q)/(p+q)),
    # p=a*b/N^2, q=m*n/N^2. All inputs are nonnegative.
    x=a*b;y=m*n
    if x<y:return edge(m,n,a,b)
    if not x:return 0
    if not y or x*S>=ehi*y:
        return cp*(x-y)-cm*(x+y)
    # K dominates even if the p/q branch test could not be resolved.
    return (x-y)*(logs(a)[1]+logs(b)[1]-logs(m)[0]-logs(n)[0])
@cache(None)
def left(i,j,k,sign):
    return (edge(N+i,N+j,N-i,N+sign*k)+edge(N+i,N-j,N-i,N-sign*k)+3)//4
@cache(None)
def orient(i):
    r=R(i)/N
    v=maxv(sqrt(A*A-(1+2*L)*r*r)-L,V*sqrt(1-r*r))
    return r,v/(1+r),v/(1-r)
@cache(None)
def clips(i):
    r=R(i)/N
    return (A-sqrt(A*A-(1+2*L)*r*r),1-V*sqrt(1-r*r))
@cache(None)
def mtail(lo,hi):
    r=R(lo+hi)/(2*N)
    y=r*odd(r)
    u=odd(r)+2*r/(1-r*r)
    result=[]
    for i in [lo,hi]:
        result.append(tuple(down(omega*(y+(R(i)/N-r)*u-D0*g)) for g in clips(i)))
    # A single chord on a single convex majorant is necessary.
    a,b=result
    z=max((0,1),key=lambda j:a[j]+b[j])
    if a[z]+b[z]<0:return 0,0
    return a[z],b[z]
@cache(None)
def tangent(j,m):
    x=R(m)/N
    z=R(j)/N
    return down(b*(phi(x)+(z-x)*odd(x)/2)/2),up((1-x*z)/sqrt(1-x*x))
@cache(None)
def qterm(i,j):
    # i is signed, so that N+i is the orientation weight.
    r=R(i)/N
    u=R(j)/N
    return (1+r)*sqrt(1-u*u)
@cache(None)
def local(i,j,sign):
    r,fp,fq=orient(i)
    g=qterm(i*sign,j)
    # pointwise choice. Also allowed if the other leg has smaller g.
    vals=[]
    for x,f0 in ((1+r,fp),(1-r,fq)):
        opt=log(x*(L+f0)/(A*g*e(tau)))
        l=maxv(R(0),minv(limit,minv(opt,log(1+f0/L))))
        H=(L+f0)*e(-l)-L
        vals.append((down(d*(1-H)/2),up(d*A*e(tau)*l/2)))
    return vals[0][0],vals[1][0],vals[0][1]+vals[1][1]
def test(box):
    lo,hi=box
    if max(hi)*10<=N:return True
    mid=[(x+y)//2 for x,y in zip(lo,hi)]
    i,j,k=mid
    a=local(i,j,1)
    f=local(i,k,-1)
    # Any fixed convex combination of the bounds using either deficit.
    # Try the two supports and their half-sum.
    pos=[True]*6
    c0,c1=mtail(lo[0],hi[0])
    for u,v,w in product(*zip(lo,hi)):
        m=N+u;n=N-u
        y,gy=tangent(v,j);z,gz=tangent(w,k)
        base=(c0 if u==lo[0] else c1)*N*N+(m*y+n*z)*N
        da=(m*a[0]+n*a[1])*N-(a[2]*m*gy*N+S-1)//S
        db=(m*f[0]+n*f[1])*N-(f[2]*n*gz*N+S-1)//S
        for slot,sig in enumerate([1,-1]):
            v0=base-left(u,v,w,sig)
            vals=(da+v0,db+v0,(da+db)//2+v0)
            for h,x in enumerate(vals):
                if x<0:pos[3*slot+h]=False
            if not any(pos[3*slot:3*slot+3]):return False
    return True
def verify():
    small()
    levels=Counter()
    stack=[((0,0,0),(N,N,N),0)]
    while stack:
        l,h,n=stack.pop()
        if test((l,h)):
            levels[n]+=1
            continue
        assert n<18,(n,l,h,tuple(v/N for v in l))
        p=[(x+y)//2 for x,y in zip(l,h)]
        for mask in product((0,1),repeat=3):
            low=tuple(p[i] if t else l[i] for i,t in enumerate(mask))
            high=tuple(h[i] if t else p[i] for i,t in enumerate(mask))
            stack.append((low,high,n+1))
    assert sum(Q(v,8**j) for j,v in levels.items())==1
    print('certified complete cube',sorted(levels.items()),'leaves',sum(levels.values()))
    print('constants c, tau, limit, d, b, omega',*[float(x.mid) for x in (c,tau,limit,d,b,omega)])
    print('supports',local.cache_info(),'signed vertices',left.cache_info())
if __name__=='__main__':
    assert __debug__
    verify()
