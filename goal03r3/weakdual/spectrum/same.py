"""Frozen bridge test function against the 16 prep density errors.
Each input is an upper RMS over the full 64 times, before or after cap as indicated.
"""
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from mpmath import iv
R=iv.mpf
sq=iv.sqrt
fees={'.7':(14240,18650),'.8':(8440,11130),'.9':(5126,6847),'1':(3191,4345),
      '1.3':(3191,4345),'1.7':(3191,4345),'2':(3191,4345)}
def rr(x):
    if hasattr(x,'_mpi_'):return x
    x=F(x)
    return R(x.numerator)/x.denominator
def objective():
    F0=np.array([.002307456,.002315679])
    P=np.zeros((4,63))
    for i in range(16):P[i%4,47+i]=1/8
    return F0,P
def optimize(D,e,o):
    u=np.array([e,o])
    c=np.cosh(D/32)
    s=np.sinh(D/32)
    C=np.array([[c,s],[s,c]])
    fq,P=objective()
    M=P.T@P
    r=np.tile(u,(63,1))
    f=np.empty_like(r)
    x=np.empty_like(r)
    z=np.empty_like(r)
    g=np.empty_like(r)
    for _ in range(60):
        z[0]=0
        x[0]=r[0]
        for i in range(1,63):
            z[i]=np.sqrt(C@(x[i-1]**2))
            x[i]=z[i]+r[i]
        m=np.linalg.norm(P@x,axis=0)/fq
        f=(M@x)/m
        g[-1]=f[-1]
        for i in range(61,-1,-1):
            g[i]=f[i]+x[i]*(C@(g[i+1]/z[i+1]))
        new=g*(8*u/np.linalg.norm(g,axis=0))
        eps=np.max(abs(new-r))
        if eps<1e-13:break
        r=new
    cost=np.linalg.norm(P@x,axis=0)@fq
    k=np.max(g/r,axis=0)
    w=g[1:]/z[1:]
    return x,z,r,k,m,w,cost
def interval(D,e,o,verbose=False):
    # Choose only an approximate tangent. Build the upper price by interval recursion.
    d=rr(D)/32
    c=(iv.exp(d)+iv.exp(-d))/2
    s=(iv.exp(d)-iv.exp(-d))/2
    x,z,r,k,m,w,cost=optimize(float(rr(D).mid),max(1e-14,float(e.b)),max(1e-14,float(o.b)))
    tau=np.array([rr(float(v)) for v in x.ravel()],object).reshape(63,2)
    ratio=np.array([rr(float(v)) for v in (z/r).ravel()],object).reshape(63,2)
    fq=[R('.002307456'),R('.002315679')]
    # For each column, a normalized Cauchy bound
    # weight slope D_{iq}=(P^T P tau)_i / tau_i, denominator m_q.
    power=[[R(0),R(0)] for i in range(63)]
    mm=[R(0),R(0)]
    for q in range(2):
        for j in range(4):
            group=range(47+j,63,4)
            total=sum(tau[i,q] for i in group)
            mm[q]+=total**2/64
            for i in group:power[i][q]=total/(64*tau[i,q])
        mm[q]=sq(mm[q])/fq[q]
    new=[R(0),R(0)];kk=[R(0),R(0)]
    for i in range(62,-1,-1):
        part=[power[i][q]/mm[q]+c*new[q]+s*new[1-q] for q in range(2)]
        for q in range(2):
            val=part[q]*(1+ratio[i,q])
            kk[q]=max(kk[q],val.b)
        if i:new=[part[q]*(1+1/ratio[i,q]) for q in range(2)]
    upper=sq(sum(mm[q]*fq[q]**2 for q in range(2))*64*(kk[0]*e**2+kk[1]*o**2))
    if verbose:
        a=iv.exp(d)
        old=sq(4*sum((a**i-1)/(a-1) for i in range(48,64))*(e*e+o*o)*(fq[0]**2+fq[1]**2))
        print('D old proposal proof ratio',D,float(old.b),cost,float(upper.b),float((upper/old).b))
    return upper.b
def capped(D,even,odd):
    # Input is RMS before cap correction, even first.
    ae,ao=[R(x)/10**9 for x in fees[D]]
    if rr(D)>1:
        ae=sq(ae**2+R('.000000495')**2)
        ao=sq(ao**2+R('.000000955')**2)
    return rr(even)+ae,rr(odd)+ao
def charge(D,even,odd,verbose=False):
    old=iv.dps
    iv.dps=43
    try:return interval(D,*capped(D,even,odd),verbose)
    finally:iv.dps=old
if __name__=='__main__':
    for D in fees:charge(D,'.00015','.00026',True)
