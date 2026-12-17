"""Full distance transfer for the minimum of a jet and the max of n fresh jets."""
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from scipy.special import ndtr
import tube
from tube import rr,frac,iv,R,phi_lo,phi_hi

def knots(a,d):
    # Distances expressed in units of t/a. The list need only end at a.
    j=max(1,(d*11)//10)
    return tuple([F(k,d) for k in range(j,min(4*d,int(d*a)+1)) if F(k,d)<a]+[a])

def guess(p,t,a,n,d):
    # Simultaneous proposals. A lower Riemann sum in r/s, s=t/a.
    p,t,a=np.broadcast_arrays(*(np.asarray(z,float) for z in (p,t,a)))
    b=a/t
    z=np.sqrt(1+2*b*b)
    grid=np.arange(max(1,(d*11)//10),4*d)/d
    grid=np.minimum(a[...,None],np.r_[grid,np.inf])
    h=1-(1-np.exp(-grid**2))**n
    dh=-np.diff(h,axis=-1,append=0.)
    end=z[...,None]*grid/b[...,None]
    low=np.full_like(t,-18.)
    high=np.full_like(t,9.)
    for _ in range(42):
        q=(low+high)*.5
        u=q/z
        integral=np.sum(dh*ndtr(u[...,None]+end),axis=-1)-h[...,0]*ndtr(u)
        y=ndtr(q)+np.exp(-(b*u)**2)/z*integral
        low=np.where(y>=p,low,q)
        high=np.where(y>=p,q,high)
    return high

def certify(p,t,a,n,d,proposal,H):
    p,t,a=map(frac,(p,t,a))
    assert 0<p<1 and t>0 and a>0
    b=rr(a/t)
    z=iv.sqrt(1+2*b*b)
    k=knots(a,d)
    weights=[H(i) for i in k]+[R(0)]
    for pad in (2,10,50,200,1000,10000):
        q=R(int(float(proposal)*10**6)+pad)/10**6
        u=q/z
        I=-weights[0]*phi_hi(u)
        for i,r in enumerate(k):
            # Positive exact difference, including when two knots nearly coincide.
            dw=max(R(0),(weights[i]-weights[i+1]).a)
            I+=dw*phi_lo(u+z*rr(r*t/a))
        y=phi_lo(q)+iv.exp(-(b*u)**2)/z*I
        if y>rr(p):
            upper=phi_hi(q)
            v=float(np.nextafter(float(upper.b),np.inf))
            assert rr(v)>=upper
            return min(1.,v)
    return 1.

def grid(p,t,a,n=64,d=16):
    """Interchangeable with tube.grid(p,t,a) when p covers the retested statistic.
    Pass raw p, *without* endpoint-discount division. t and a must be positive."""
    assert isinstance(n,int) and n>0 and isinstance(d,int) and d>=1
    old=iv.dps
    iv.dps=48
    try:
        @lru_cache(None)
        def H(x):return 1-(1-iv.exp(-rr(x*x)))**n
        args=np.broadcast_arrays(*(np.asarray(x,dtype=object) for x in (p,t,a)))
        qs=guess(*args,n,d)
        result=np.empty_like(qs,dtype=float)
        for i in np.ndindex(qs.shape):
            result[i]=certify(*(v[i] for v in args),n,d,qs[i],H)
        return result
    finally:iv.dps=old

if __name__=='__main__':
    from scipy.integrate import quad
    from scipy.special import ndtri
    ts=[1.,2.,3.,5.,6.,7.,7.5]
    aa=[1.75,2.,2.5,2.625,3.,3.25,3.5]
    p=F('4.4e-6')
    narrow=grid(p,ts,aa)
    fine=grid(p,ts,aa,d=64)
    for t,a,b,c in zip(ts,aa,narrow,fine):
        base=tube.upper(float(p)/(1-(1-np.exp(-a*a))**64),t,a)
        q=ndtri(c)
        def f(r):
            g=np.exp(-(r*a/t)**2)
            return g*(1-(1-g)**64)*np.exp(-.5*(q+r)**2)/np.sqrt(2*np.pi)
        y=ndtr(q)+quad(f,0,t,epsabs=1e-18)[0]
        print('t a endpoint steps16 steps64 exact-at-q',t,a,base,b,c,y)
        assert y>=float(p)
