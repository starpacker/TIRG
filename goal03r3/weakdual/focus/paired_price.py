"""Joint upper on profile with doubled quadratic transfer, excluding epsilon."""
from pathlib import Path
import sys
import numpy as np
from fractions import Fraction as F
from functools import lru_cache
from mpmath import iv
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import cones
from cones import rr,R
import reprice
coefficient=F('3.4')

@lru_cache(None)
def stat():
    """Pay (1+tau)*stat, and use Q=(1+tau)*4/3.4+4/16 instead of 4/1.7.
    Assumes an additional enclosure on the original fifth column and uses
    a simultaneous event over dyadic quadratic multipliers and truncations.
    """
    iv.dps=40
    from runpy import run_path
    assert run_path(str(reprice.profile/'range_price.py'))['bound']()>R('.61')
    a=reprice.input_data()
    with np.load(reprice.profile/'joint_1024.npz') as f:
        means=f['means'][:,4]
        high=f['maximum'][:,4]
        assert means.shape==(1024,) and np.all(means>=0) and np.all(means<=high)
        assert max(F(float(z)) for z in high)*F('1.000001')+F('.00000002')<F('.2')
        v=sum(F(float(x)) for x in means)*F('1.000001')/1024+F('.00000002')
    excess=cones.charge()
    N=2**26
    m=1
    k=2
    assert coefficient==F('1.7')*(2**m)
    L=11600//2**k
    t=F('.999')/L
    upper=F(a,2**44* N)/(F('.999')/11600)+(2**m-1)*v
    b=t*(F('1.5')+(2**m-1)*F('.2'))
    assert b<1 and L==2900
    confidence=(10+iv.log(m*(m+1)*k*(k+1)))/(N*rr(t))
    value=rr(upper*(1+b/(2*(1-b))))+confidence+excess
    out=value/R('.61713520')
    print('added fifth mean, confidence, analytic excess, net upper, with partition',
          float(v),float(confidence.b),float(excess),float(value.b),out.b)
    return out.b
if __name__=='__main__':stat()
