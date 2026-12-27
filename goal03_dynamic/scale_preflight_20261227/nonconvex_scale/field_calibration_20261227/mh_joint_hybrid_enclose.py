"""Hybrid conditional and marginal sign information certificate: rational boxes, interval evaluation.
Adapts archived independent direct.py for new JS support. No physical sampling.
"""
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
from itertools import product
from mpmath import iv
from pathlib import Path
import json
assert __debug__
iv.dps=51
R=iv.mpf
C=R('.7007'); D=R('2.92')
k=R('1.37')
a=1/(1-iv.exp(-k))
t=R('1.74')
c=(a-1)*(iv.exp(t)+iv.exp(-t))/2
V=(2*a-1)/(iv.sqrt(2*a-1+c*c)+c)
x=R('5.2')
s=(iv.exp(x)-iv.exp(-x))/2
h=(iv.exp(x)+iv.exp(-x))/2
@lru_cache(None)
def val(v):return R(v.numerator)/v.denominator
def mn(x,y):return (x+y-abs(x-y))/2
def mx(x,y):return (x+y+abs(x-y))/2
@lru_cache(None)
def entropy(P,Q):
    if P<Q:return entropy(Q,P)
    if P==Q:return R(0)
    p=val(P);q=val(Q)
    if Q==0 or p>q*iv.exp(x):return (p-q)*(x+s)-(p+q)*(h-1)
    return (p-q)*iv.log(p/q)
@lru_cache(None)
def cap(i,j,k):
    return mx(*[(entropy((1+i)*(1+j),(1-i)*(1+t*k))+entropy((1+i)*(1-j),(1-i)*(1-t*k)))/4 for t in [1,-1]])
@lru_cache(None)
def D0(i):
    r=val(i)
    return a-iv.sqrt(a*a-(2*a-1)*r*r),1-V*iv.sqrt(1-r*r)
@lru_cache(None)
def knee(i,u):
    x=val(i);r=val(u)
    return x*iv.log((1+r)/(1-r))+(x-r)*2*r/(1-r*r)
@lru_cache(None)
def band(i0,i1,z):
    x=R('3.266')
    if z=='A':
        out=[tuple(x*D0(i)[e] for i in (i0,i1)) for e in [0,1]]
        if i1<1:out.append(tuple(knee(i,i) for i in (i0,i1)))
        return tuple(-a for a in min(out,key=lambda p:float(sum(p).mid)))
    t=(i0+i1)/2
    return max([(R(0),R(0))]+[tuple(R('.56')*(knee(i,t)-x*D0(i)[e]) for i in (i0,i1)) for e in (0,1)],key=lambda p:float(sum(p).mid))
@lru_cache(None)
def slope(i,j):
    y=val(j)
    t=val(i)
    return ((1+y)*iv.log(1+t)+(1-y)*iv.log(1-t))*R('1.115'),(1-y*t)/iv.sqrt(1-t*t)
@lru_cache(None)
def test(i,v,a,z):
    y=val(v)
    t=val(i)
    g=(1+a*t)*iv.sqrt(1-y*y)
    H=R('1.14') if z=='A' else R('1.44')
    def one(b):
        r=mn(2*C*(b/u-1),H)
        return mx(-R('.32'),r)
    variants=[]
    for b in ['.225','.25','.3']:
        u=mn(iv.sqrt(1+t*t),g*iv.exp(R(b)))
        f=one(1+t);l=one(1-t)
        T=mx(R(0),(f+l)/2+(f*f+l*l)/(8*C))
        pen=T*iv.exp(R('.225'))+mx(T-R('.03'),R(0))*(iv.exp(R('.25'))-iv.exp(R('.225')))+mx(T-R('.35'),R(0))*(iv.exp(R('.30'))-iv.exp(R('.25')))
        variants.append((f/2,l/2,pen))
    return max(variants,key=lambda r:float((r[0]*(1+t)+r[1]*(1-t)-r[2]*g).mid))
@lru_cache(None)
def part(i,j,mi,mj,a,z):
    m=1+val(i);n=1-val(i)
    t=1+a*val(i)
    u,v,w=test(mi,mj,a,z)
    x,y=slope(mj,j)
    return D*(m*u+n*v-t*y*w),t*x

# Hybrid 4.44 conditional JS + 2.5 marginal JS is convex in (y,z) at fixed r and concave in r at
# fixed (y,z).  Tangent at midpoint (y,z) for each r endpoint,
# then interpolate in r. This gives a simultaneous multilinear lower support.
L=R("4.44"); E=R("2.5")
@lru_cache(None)
def ph(i):
    if abs(i)==1:return iv.log(2)
    v=val(i)
    return ((1+v)*iv.log(1+v)+(1-v)*iv.log(1-v))/2
@lru_cache(None)
def ah(i):
    v=val(i);return iv.log((1+v)/(1-v))/2
@lru_cache(None)
def j_support(r,y,z,ym,zm,sg):
    m=(1+r)/2;n=(1-r)/2;v=m*ym+n*sg*zm
    base=L*(val(m)*ph(ym)+val(n)*ph(zm))-(L-E)*ph(v)
    gy=val(m)*(L*ah(ym)-(L-E)*ah(v));gz=val(n)*(L*ah(zm)-(L-E)*sg*ah(v))
    return base+gy*val(y-ym)+gz*val(z-zm)
@lru_cache(None)
def bcap(r,y,z,sg):
    return (entropy((1+r)*(1+y),(1-r)*(1+sg*z))+
            entropy((1+r)*(1-y),(1-r)*(1-sg*z)))/4
def local(box,sg):
    # On this region K''/phi''<= 4/(1-.31^2) < 4.44.
    # Direction posterior bounds follow by checking linear multi-affine
    # inequalities in the four nonnegative weights.
    if box[0][1]>Q(1,8):return False
    for r,y,z in product(*box):
        for ss in (1,-1):
            p=(1+r)*(1+ss*y);q=(1-r)*(1+ss*sg*z)
            if abs(p-q)>Q(31,100)*(p+q):return False
    return True
def good(box,sg):
    if local(box,sg):return True
    i,j,k=[(a+b)/2 for a,b in box]
    b=band(*box[0],'B')
    ok=[True]*6
    for r,y,w in product(*box):
        l,_=part(r,y,i,j,1,'B')
        t,_=part(r,w,i,k,-1,'B')
        q=b[int(r!=box[0][0])]-bcap(r,y,w,sg)
        jj=j_support(r,y,w,j,k,sg)
        for nd,d in enumerate((l,t,(l+t)/2)):
            ok[nd]=ok[nd] and bool(d+q+jj>0)
            ok[nd+3]=ok[nd+3] and bool(d+q>0)
        if not any(ok):return False
    return True
def run(sg):
    eps=R(1)/8
    assert 4/(1-R('.31')**2)<L
    assert (1+iv.sqrt(1+eps*eps))/(C*(1-eps*eps))<D
    assert 2*C*(1-(1-eps)/iv.sqrt(1+eps*eps))<R('.32')
    assert 2*C*((1+eps)/iv.sqrt(1+eps*eps)-1)<R('1.44')
    queue=[(((Q(),Q(1)),)*3,0)];count=Counter();fail=[]
    visits=0
    while queue:
        box,dep=queue.pop();visits+=1
        if good(box,sg):
            count[dep]+=1;continue
        if dep>=66:
            print('UNRESOLVED',sg,box,flush=True);return
        dim=dep%3;left,right=box[dim];mid=(left+right)/2
        for lr in ((left,mid),(mid,right)):
            queue.append((box[:dim]+(lr,)+box[dim+1:],dep+1))
        if visits%10000==0: print('progress',sg,visits,len(queue),max(count,default=0),flush=True)
    assert sum(Q(k,2**i) for i,k in count.items())==1
    print('PASS',sg,sum(count.values()),'cells',sorted(count.items()),flush=True)
if __name__=='__main__':
    for sg in (1,-1):run(sg)
