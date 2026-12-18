"""Conditioned lower certificate for the original B three-leg score."""
from fractions import Fraction as F
from functools import lru_cache
import passive as M
from passive import R,iv,sqrt,C,P,root,h,c,J
import accepted as A
from goal03r3.orthogonal import reversible_edge as local
import sys

def upper(v,verbose=False):
    if verbose:print(v)
    return v.b

@lru_cache(None)
def prices():
    m=local.price()
    residual=A.prices()**2/2
    assert residual>m
    return m,residual

def price(even,odd,stop,verbose=True):
    iv.dps=43
    m,l=prices()
    # Guard the one-dimensional concavity domain directly.
    N=C.n48(F(even),F(odd),False)
    r=C.radius(N,16)
    assert r<R('.213') and l*l>(1+r*r)*m*m
    clean=(m+r*sqrt(l*l-m*m)).b
    nx=C.noise(r).b
    mismatch=R('.48')**2*R('3.26155e-8')
    second=(clean+nx+mismatch).b
    loss=R('1.0784479449e-6')
    mu=(P.num(stop)-loss).a
    assert mu>0 and R('.48')*mu/250<second
    kl=(2*(mu/250)**2/second).a
    if verbose:
        print('passive second, orbit RMS, radius, true clean via H, noise, mismatch',*[float(x.b) for x in (m,l,r,clean,nx,mismatch)])
        print('mean / .004, second, KL',mu,second,kl,flush=True)
    M.rebase.guard()
    return mu,second,kl

if __name__=='__main__':
    assert len(sys.argv)==4
    price(*map(F,sys.argv[1:]))
