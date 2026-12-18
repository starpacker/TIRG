"""Gaussian tail table with exact integer rounding and interpolation only by monotonicity."""
from mpmath import iv
from fractions import Fraction as F
from functools import lru_cache
from math import ceil
H=8192
M=14*H
P=10**65
@lru_cache(None)
def grid():
    iv.dps=90
    x=iv.exp(-iv.mpf(1)/(2*H*H))*P
    y=iv.mpf(P)/iv.sqrt(2*iv.pi)
    a=int(x.a)
    b=int(y.a)
    assert a<=x<a+1 and b<=y<b+1
    down=a*a//P
    up=((a+1)**2+P-1)//P
    lower=[b];upper=[b+1]
    u,v=a,a+1
    for i in range(M):
        lower.append(lower[-1]*u//P)
        upper.append((upper[-1]*v+P-1)//P)
        u=u*down//P
        v=(v*up+P-1)//P
    flo=[0]*(M+1)
    cei=[0]*(M+1)
    lo=0
    hi=(upper[-1]*H+13)//14
    cei[-1]=(hi+H-1)//H
    for i in range(M-1,-1,-1):
        lo+=lower[i+1];hi+=upper[i]
        flo[i]=lo//H
        cei[i]=(hi+H-1)//H
    assert 0<flo[0]<=P//2<=cei[0]<P
    return flo,cei
def bounds(z):
    if z<0:
        a,b=bounds(-z)
        return P-b,P-a
    lower,upper=grid()
    k=int(z*H)
    l=ceil(z*H)
    return lower[min(l,M)],upper[min(k,M)]
def weights(base):
    # One upper discrete distribution. Round all survivals up before differencing.
    p=P
    out=[]
    for x,y in base:
        n=ceil(y*P)
        if n<p:
            assert x>0
            out.append((x,p-n))
            p=n
    return out,p
def price(base):
    rows,last=weights(base)
    iv.dps=90
    vals=[]
    for j in list(range(25,201,5))+list(range(202,801,2))+list(range(810,1301,10)):
        x=F(j,100)
        y=iv.exp(iv.mpf(j)/100)*P
        e=int(y.a)
        assert e<=y<e+1
        val=last*P**2
        for m,fac in rows:
            lo=x/m-m/2
            hi=lo+m
            worst=min(P**2,bounds(lo)[1]*P-e*bounds(hi)[0])
            assert worst>=0
            val+=fac*worst
        vals.append((e+1,val))
    @lru_cache(None)
    def transport(p):
        q=ceil(p*P*P)
        return F(min([P**3]+[e*q+v for e,v in vals]),P**3)
    return transport
