"""Distribution transfer integrating all inner real radii of one fixed jet statistic."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import importlib.util
import numpy as np
from scipy.special import ndtr,ndtri
from mpmath import iv
_old=iv.dps
_spec=importlib.util.spec_from_file_location('_tube_normal',Path(__file__).resolve().parents[1]/'clock/normal.py')
norm=importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(norm)
iv.dps=_old
R=iv.mpf
def frac(x):
    if isinstance(x,(float,np.floating)):return F.from_float(float(x))
    return F(x)
def rr(x):return norm.rr(frac(x))
def phi_lo(x):
    step=norm.step
    k=int(float(x.a)*step)-2
    if k<=-18*step:return R(0)
    k=min(k,18*step)
    assert R(k)/step<=x
    return norm.cdf(-k).a
def phi_hi(x):return (1-phi_lo(-x)).b
def guess(p,t,a,m,extra,infinite):
    p,t,a,m,e=np.broadcast_arrays(*(np.asarray(x,float) for x in (p,t,a,m,extra)))
    b=a/(t+m); c=b*m
    s=np.sqrt(1+2*b*b)
    low=np.full_like(t,-16.)
    high=np.full_like(t,8.)
    ep=ndtri(e)
    for _ in range(45):
        q=(low+high)/2
        r0=np.clip(ep-q,0,t)
        u=(q+2*c*b)/s
        H=1 if infinite else ndtr(u+s*t)
        y=np.exp(-(c+b*r0)**2)*(ndtr(q+r0)-e)+e*np.exp(-a*a)
        y+=np.exp(-((b*q-c)/s)**2)*(H-ndtr(u+s*r0))/s
        low=np.where(y>=p,low,q)
        high=np.where(y>=p,q,high)
    return high
def certify(p,t,a,m,extra,infinite,proposal):
    p,t,a,m,e=map(frac,(p,t,a,m,extra))
    assert 0<p<=1 and t>0 and a>0 and m>=0 and 0<=e<1
    assert not infinite or e==0
    b=rr(a/(t+m))
    c=b*rr(m)
    z=iv.sqrt(1+2*b*b)
    for pad in (2,10,50,500,5000,50000):
        q=F(int(float(proposal)*10**6)+pad,10**6)
        r0=max(F(0),min(t,frac(ndtri(float(e))-float(q)))) if e else F(0)
        u=(rr(q)+2*c*b)/z
        upper=R(1) if infinite else phi_lo(u+z*rr(t))
        lower=phi_hi(u+z*rr(r0))
        w=iv.exp(-((b*rr(q)-c)/z)**2)/z
        H=iv.exp(-(c+b*rr(r0))**2)*(phi_lo(rr(q+r0))-rr(e))+rr(e)*iv.exp(-rr(a)**2)
        H+=w*(upper-lower)
        if H>rr(p):
            y=phi_hi(rr(q))
            v=F(float(np.nextafter(float(y.b),np.inf)))
            if v>1:return F(1)
            assert rr(v)>=y
            return v
    return F(1)
def upper(p,t,a,m=0,extra=0,infinite=False):
    """Returns an upward float for P(S>v), for event P(U_{t,a}>v)<=p.
    m is a uniform intercept limit outside exceptional mass extra. Use m=extra=0
    for ordinary jets. infinite=True requires scale-only (globally valid) bounds."""
    return float(grid(p,t,a,m,extra,infinite).item())
def grid(p,t,a,m=0,extra=0,infinite=False):
    """Broadcasting version. Pass probabilities in shape (nranks,1) for rank x cell."""
    old=iv.dps
    iv.dps=48
    try:
        args=np.broadcast_arrays(*(np.asarray(x,dtype=object) for x in (p,t,a,m,extra)))
        qs=guess(*args,infinite)
        y=np.empty_like(qs,dtype=float)
        for j in np.ndindex(qs.shape):
            value=certify(*(x[j] for x in args),infinite,qs[j])
            y[j]=float(value)
        return y
    finally:iv.dps=old
if __name__=='__main__':
    p=F('2.1e-6')
    for t,a in ((1.,1.5),(2.,2.),(3.,2.25),(4.,2.5),(5.,2.5)):
        old=ndtr(ndtri(float(p)*np.exp(a*a))-t)
        new=upper(p,t,a)
        print('radius scale baseline full gain offset infinite',t,a,old,new,old/new,upper(p,t,a,.8,1e-8),upper(p,t,a,infinite=True))
