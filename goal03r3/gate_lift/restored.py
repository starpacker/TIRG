"""Current 195/199/204-only price, replacing gate_fix/endpoint.py.
This module preserves the quote() interface and throws away all 283 data.
"""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
base=here.parent/'gate_fix'
sys.path.insert(0,str(base))
from endpoint import checked,p,functional,R,rr,iv,F
from functools import lru_cache
from verified import load
dynamic='.000592806'
@lru_cache(None)
def check():
    checked()
    assert load()['price']()<R('.000031940884')
    src=(base/'heat.py').read_text('utf-8-sig')
    assert src.count('.000030919527')==1
    g={'__name__':'gate204'}
    exec(src.replace('.000030919527','.000031940884'),g)
    assert g['verify']()<R(dynamic)
def quote(even,odd,kappa=None,*,high_only=False):
    check()
    print('195/199/204 only. Conditional on chain.py and corrected Gibbs events.')
    u=p.static()
    cost=functional.transfer(p.prior.residual(even,odd))[0]
    d=p.barrier()
    x=rr(u)+R(dynamic)+cost+d
    delta=(x/(1-iv.exp(-R('1.37')))).b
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
