"""Upper supporting lines for a smoothed stopped call with projected preparation."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import ceil,isqrt
import numpy as np
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'clock'))
from normal import iv,R,rr,cdf,step
iv.dps=42
# Integer meshes for value and Gaussian argument. The latter is from normal.py.
Q=10**10
assert step==10**7
def ceilroot(x):
    n=isqrt(x.numerator//x.denominator)
    u=n+(n*n<x)
    assert u*u>=x
    return u
def up(x):
    n=int(x.b)+1
    assert R(n)>=x
    return n
@lru_cache(None)
def lines(action):
    sig=ceilroot(2*action*step**2)
    assert 0<sig<step
    v=R(sig)/step
    # For U=Q(z), b(U)=Q(z+v) is convex. Replace b by a tangent minorant
    # on each interval, then maximize the resulting convex quadratic at endpoints.
    z=list(range(-7*step,8*step+1,step//16))
    endpoints=[R(1)]+[cdf(i) for i in z]+[R(0)]
    mids=[z[0]]+[(x+y)//2 for x,y in zip(z,z[1:])]+[z[-1]]
    us=[];bs=[]
    for i,j in enumerate(mids):
        m=iv.exp(-v*R(j)/step-v*v/2)
        a=cdf(j+sig)
        b=cdf(j)
        for u in endpoints[i:i+2]:
            t=a+m*(u-b)
            us.append(min(Q,up(Q*u)))
            bs.append(-up(-Q*t))
    return tuple(us),tuple(bs)
def hinges(a,alpha):
    # Integer affine functions slope * w + intercept * k. Round upward.
    u,b=lines(a)
    add=[ceil(F(x*x,4*Q)/alpha)-y for x,y in zip(u,b)]
    # Remove dominated slopes / intersections using integer cross products.
    stack=[]
    for x,y in sorted(set(zip(u,add))):
        if stack and x==stack[-1][0]:stack.pop()
        while len(stack)>=2:
            (p,q),(r,s)=stack[-2:]
            if (q-s)*(x-r)<(s-y)*(r-p):break
            stack.pop()
        stack.append((x,y))
    assert max(abs(t) for p in stack for t in p)<=Q
    return np.array(stack,dtype=np.int64)
def cost(z,h,t,w,m,N,strike_units=10000):
    # z,h multiplied by 100 are integer; use extra factor 4 for chord nodes.
    assert 0<z<=40 and 0<h<=F(1,4) and 0<t<=F('.225')
    ks=[(z*(1+h*F(i,4)))*4*strike_units for i in range(-4,5)]
    assert all(v.denominator==1 for v in ks)
    k=np.array(ks,dtype=np.int64)
    assert k.max()<=2000000 and k.min()>0 and w.max()==1000
    total=4*strike_units
    best=[None]*9
    assert (400000+2000000)*Q<2**63
    assert np.all(m>=0) and w.min()>=0
    # One alpha controls the penalty for a fixed positive call.
    for v in (29,34,39,44,49,55,62,72,84,100):
        alpha=F(v,100)
        e=hinges(t,alpha)
        x=e[:,0,None]*w[None,:]*(total//100)
        for i,key in enumerate(k):
            vec=np.maximum(0,(x+e[:,1,None]*key).max(0))
            # Python integers for the weighted sum.
            score=F(sum(int(x)*int(y) for x,y in zip(vec,m)),int(m.sum())*Q*total)
            extra=alpha*N*N*total/int(key)
            val=(score+extra,v,extra)
            if best[i] is None or val<best[i]:best[i]=val
    def average(col):return sum((x[col]+y[col])/16 for x,y in zip(best,best[1:]))
    return average(0),average(2),[v[1] for v in best]
def verify():
    from scipy.special import ndtr
    rng=np.random.default_rng(3991)
    for t in (F('.06'),F('.08'),F('.14'),F('.21')):
        for alpha in (F('.29'),F('.44'),F('1')):
            e=hinges(t,alpha)
            w=np.exp(rng.uniform(-2,3,4096))
            a=(w[:,None]*(e[:,0]/Q)+e[:,1]/Q).max(1)
            for s in range(-160,201):
                v=s/20
                p=ndtr(-v)
                val=p*w+p*p/(4*float(alpha))-ndtr(-v-(2*float(t))**.5)
                assert np.min(a-val)>-1e-13
            print(float(t),float(alpha),len(e),'checked')
if __name__=='__main__':verify()
