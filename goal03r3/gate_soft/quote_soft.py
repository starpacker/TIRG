"""Quote for the original preparation and camera with the signed gate upper bound.
RMS inputs cover pre-capture indices 0..47, denominator 64, in 1e-9 units.
"""
from pathlib import Path
from functools import lru_cache
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import certificate
sys.path.insert(0,str(here.parent/'gate_lift'))
from restored import F,rr,p,functional,iv,R
dynamic='.000379218'
@lru_cache(None)
def check():
    assert __debug__
    assert certificate.evaluate()<R(dynamic)
def quote(even,odd,kappa=None,*,high_only=False):
    check()
    u=rr(p.static())
    cost=functional.transfer(p.prior.residual(even,odd))[0]
    d=p.barrier()
    delta=((u+cost+d+R(dynamic))/(1-iv.exp(-R('1.37')))).b
    js=(R('.799')*delta).b
    fee=R('.000320498' if high_only else '.000183902')
    I=(R('3.415')*delta+fee).b
    print('A upper, B mixture JS, D_v',I,js,delta)
    if kappa is None:return I,js,delta
    assert F(kappa)>=0
    from lines import bound
    B=bound(rr(kappa)+js)
    print('B upper with external kappa',B)
    return I,js,delta,B
if __name__=='__main__':
    assert len(sys.argv) in (3,4)
    quote(*sys.argv[1:])
