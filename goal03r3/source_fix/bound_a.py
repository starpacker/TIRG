"""Camera A second moment and clipped mean, with corrected occupation law."""
from fractions import Fraction as F
import rebase
cal=rebase.install()
rebase.add('adjoint')
rebase.add('pupil/audit')
import centered as c
import power_window as w
import power_tv as tv
from thermal import clock
from mpmath import iv
from functools import lru_cache
R=iv.mpf
rebase.agree(clock)
assert w.grid is cal.grid and tv.excess==cal.c18.excess

@lru_cache(None)
def transfers():
    save=iv.dps
    iv.dps=43
    try:
        fee=tv.price('2.36',verbose=True)
        d48,d64=tv.totalvariation()
        assert fee<R('.106401e-6') and d64<R('3.26155e-8')
        return fee,d64.b
    finally:iv.dps=save

def price(even,odd,verbose=True):
    assert F(even)>=0 and F(odd)>=0
    saved=iv.dps
    iv.dps=43
    try:
        transfers()
        N=c.n48(even,odd,verbose=verbose)
        q,r,innovation=c.occupation(N,verbose=verbose)
        d=c.moments()
        p=c.projected(R('.93'),R('.075'),d,q,r,innovation,verbose)
        nu=R('.000748')
        noise=2*nu*(2*d['hi']+(q+r)*c.sqrt(d['hi']/30))+2*nu**2
        transfer=R('2.36')**2*R('3.26155e-8')
        total=(p+noise+transfer).b
        if verbose:print('A corrected noise, transfer, second upper',noise.b,transfer.b,total,flush=True)
        rebase.guard()
        return total
    finally:iv.dps=saved

if __name__=='__main__':
    import sys
    if len(sys.argv)==3:price(*sys.argv[1:])
    else:
        assert len(sys.argv)==1
        transfers()
