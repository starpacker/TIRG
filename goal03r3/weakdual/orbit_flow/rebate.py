"""Signed adjustment to the unnormalized *joint* profile price."""
from pathlib import Path
from fractions import Fraction as F
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import integrate,range_check
from mpmath import iv
R=iv.mpf
def rr(x):
    if hasattr(x,'_mpi_'):return x
    q=F(x)
    return R(q.numerator)/q.denominator
def adjustment(average_error,verbose=True):
    """Input is ||rho*-v||_2 (RMS, absolute units), not its square.
    Add the returned endpoint once to the profile price BEFORE dividing by 12.
    """
    old=iv.dps;iv.dps=45
    try:
        r=rr(average_error)
        assert r>=0
        bound,z=range_check.bounds()
        assert bound<20 and z<R('.636055')
        correction=rr(integrate.check())
        density=16*r**2/220
        protect=iv.exp(-15)*(iv.exp(2*R('.09')*R('1.138'))-1)
        out=(correction+density+protect).b
        if verbose:print('static, average error, protection, signed joint adjustment',
             *[float(a.b) for a in (correction,density,protect,out)],flush=True)
        return out
    finally:iv.dps=old

def extra_adjustment(raw_profile,average_error,verbose=True,improve=True):
    """Increment ONLY, beyond adjustment(). raw_profile is the unmodified
    twelve-symbol joint price before division by 12 and before TV.
    Give zero for average_error only if +4/48 is already in the joint penalty.
    """
    import extra,innovation
    assert Path(extra.__file__).resolve()==here/'extra.py'
    old=iv.dps;iv.dps=45
    try:
        r=rr(average_error)
        raw=rr(raw_profile)
        assert r>=0 and raw>=0
        bound,tau,fixed=innovation.constants(verbose)
        if improve:
            from martingale_bounds import improved
            fixed=min(fixed.b,improved(verbose))
        base,z=range_check.bounds()
        assert z<R('.636055') and bound<20
        assert iv.exp(-R('8.25'))+iv.exp(-R('8.5'))<R('.000465')
        correction=rr(extra.check())
        density=4*r**2/48
        increment=(correction+density+tau*raw+fixed).b
        if verbose:print('orthogonal static, density, profile, dynamics, added signed adjustment',
                       *[float(x.b) for x in (correction,density,tau*raw,fixed,increment)],flush=True)
        return increment
    finally:iv.dps=old
if __name__=='__main__':
    assert len(sys.argv) in (2,3)
    print('conditional on supplied profile mean-density error RMS',sys.argv[1])
    first=adjustment(sys.argv[1])
    print('signed joint adjustment, first only',first)
    if len(sys.argv)==3:
        second=extra_adjustment(sys.argv[2],sys.argv[1])
        print('combined signed joint adjustment',(first+second).b)
