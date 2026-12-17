"""Deterministic direct bounds for w_48,...,w_63, no samples."""
from pathlib import Path
from functools import lru_cache
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'visible/shift'))
import steep as st
from steep import vars0,sq,iv,R,moments,comb,factorial

@lru_cache(None)
def calc():
    old=iv.dps
    iv.dps=39
    try:return _columns()
    finally:iv.dps=old

def _columns():
    q=R('2.67010586735269')
    corr=st.curvature()
    x4=R(3)/q**2-1/q**4+corr*sq(R(105))/q**2
    assert x4<R('.69')
    out={}
    for n in range(48,64):
        z,vmin,low,high,v3,d=vars0(n)
        l,m=st.gaussian(n=n)
        mu={}
        for p in (2,4,6):
            allzero=R(0) if p<4 else l**p*comb(p,4)*factorial(p-4)/(2**((p-4)//2)*factorial((p-4)//2)*q*q)
            mu[p]=(m[p]-allzero+corr*sq(m[2*p])).b
        mu[8]=moments('2.3',n)[3]
        # Even w-1 can be centered because rho has unit mass.
        u=1-z/2
        E=sq(mu[4]*u**2/4+mu[6]*u/24+mu[8]/576)+d
        O=sq(mu[6]/36+z*z*mu[2]/4)
        O0=sq(mu[2]*u**2+mu[4]*u/3+mu[6]/36)
        # Subtract low X0, with low an actual *lower bound* on E grad_0 u.
        J=sq((high-low.a)**2+v3)+O
        assert R('.267')<low and high>low
        out[n]=tuple(x.b for x in (E,O0,sq(E**2+O0**2),sq(E**2+J**2),low.a,
                                       mu[2],mu[4],sq(E**2+O**2),O,high))
    return out
if __name__=='__main__':
    for n,v in calc().items():print(n,*[float(x) for x in v])
