"""One bit, same three times. Charge all searches externally."""
from fractions import Fraction as F
import math
import numpy as np
from scipy.special import betaln, gammaln, logsumexp
from pair_check import bounds,equilibrium

def logmix(counts,d):
    a,c,b=map(int,counts)
    m,r=divmod(c,d)
    t=np.arange(m+2,dtype=float)
    j=betaln(.5*(t+1),1+a/d)+betaln(.5*(t+1),1+b/d)-math.log(4)
    v=j[:-1]
    if r:
        v=np.logaddexp(v,math.log(math.expm1(r/d*math.log(2)))+j[1:])
    return float(logsumexp(v+gammaln(m+1)-gammaln(t[:-1]+1)-gammaln(m+1-t[:-1])))

def sup(counts,d):
    a,c,b=counts
    n=a+b+c
    if c*c<=4*a*b:return 0.
    p=(2*b+c)/(2*n)
    return math.fsum(u*math.log(u/n/v) for u,v in
        zip(counts,[(1-p)**2,2*p*(1-p),p*p]) if u)/d

def fixed(counts,d):
    return math.fsum(u*math.log(v) for u,v in zip(counts,[.6,1.6,.1]))/d

def mask(turn):
    w=np.remainder(turn,1.)
    return (w<.10)|((w>=.14)&(w<.24))|((w>=.28)&(w<.38))|((w>=.42)&(w<.52))

def pack(bits):
    return int.from_bytes(np.packbits(bits,bitorder='little'),'little')

def counts(z,n,k,g):
    right=z>>(2*k+g)
    both=(z>>k)&(z>>(k+g))&((1<<(n-2*k-g))-1)
    a=(both&z&right).bit_count()
    c=(both&(z^right)).bit_count()
    return a,c,both.bit_count()-a-c

def words(z,n,k):
    out=[(1<<(n-2*k))-1]
    for x in (z,z>>k,z>>(2*k)):out=[a for w in out for a in (w&~x,w&x)]
    return [w.bit_count() for w in out]

def certificate(w):
    N=sum(w)
    w=[F(v,N) for v in w]
    q=w.copy()
    q[1]=q[4]=(w[1]+w[4])/2
    q[3]=q[6]=(w[3]+w[6])/2
    e=q[2]+q[3]-q[1]-q[5]
    q[2]-=e/2
    q[5]+=e/2
    tv=sum(abs(x-y) for x,y in zip(w,q))/2
    if min(q)<0 or tv>F(1,500):return
    p=sum(q[4:])
    if not 0<p<1:return
    r=1-(q[2]+q[3])/(p*(1-p))
    s=1-(q[1]+q[3])/(p*(1-p))
    if not (0<r<1 and r*r<=s<r):return
    if min(x+y-v for x,y,v in zip(equilibrium(q),w,q))<=0:return
    return tv,r,s,bounds(w,q)[0]

def row(n,k,w,B):
    T=(w[7],w[3]+w[6],w[2])
    cert=certificate(w)
    if cert is None:return
    tv,r,s,U=cert
    cap=U*F(sum(w),k)
    if cap>1:return
    return dict(k=k,words=w,B=B,tv=float(tv),r=float(r),s=float(s),
                pair_cap=float(cap),Tlog=logmix(T,k),Blog=logmix(B,k+1),
                legacy=min(fixed(T,k),fixed(B,k+1)))

def scan(bits,lags):
    """Exact gates, upper bound pruning. Both scores under identical gates."""
    bits=np.asarray(bits,dtype=bool)
    assert bits.ndim==1
    z=pack(bits)
    n=len(bits)
    jobs=[]
    for k in lags:
        k=int(k)
        if 2*k+1>=n:continue
        T,B=[counts(z,n,k,g) for g in [0,1]]
        jobs.append((min(sup(T,k),sup(B,k+1)),k,T,B))
    best=old=None
    for ceil,k,T,B in sorted(jobs,reverse=True):
        if best and ceil+1e-6<best['score'] and min(fixed(T,k),fixed(B,k+1))<=old['legacy']:
            continue
        w=words(z,n,k)
        assert T==(w[7],w[3]+w[6],w[2])
        a=row(n,k,w,B)
        if not a:continue
        a['score']=min(a['Tlog'],a['Blog'])
        if best is None or a['score']>best['score']:best=a
        if old is None or a['legacy']>old['legacy']:old=a
    return dict(n=n,ones=z.bit_count(),best=best,legacy_best=old)
