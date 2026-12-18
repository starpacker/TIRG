"""Quote for the signed gate and positive-part action transform.
Inputs are 0..47 pre-capture RMS (denominator 64) in units of 1e-9.
Use a fresh Python interpreter.
"""
from pathlib import Path
from functools import lru_cache
from importlib.util import spec_from_file_location,module_from_spec
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
spec=spec_from_file_location('action_replay',here/'verified.py')
m=module_from_spec(spec)
spec.loader.exec_module(m)
sys.path.insert(0,str(here.parent/'gate_soft'))
import quote_soft as old
from quote_soft import F,rr,p,functional,iv,R
dynamic='.000310599'
@lru_cache(None)
def check():
    assert __debug__
    raw=old.certificate.evaluate()
    assert raw-old.certificate.dynamic()<R('.000194076044')
    assert m.price.evaluate()<R(dynamic)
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
