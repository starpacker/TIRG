"""Frozen camera. 0..47 pre-capture RMS with denominator 64, in 1e-9 units."""
from functools import lru_cache
import sys
from assess import p,F,rr,R,iv,functional,assess
dynamic='.000262754'
@lru_cache(None)
def check():
    assert __debug__
    assert assess()<R(dynamic)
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
    if len(sys.argv)==1:
        for e,o in [('132441.733382','261850.750913'),('150000','260000'),('0','0')]:
            print('example',e,o)
            quote(e,o)
    else:
        assert len(sys.argv) in (3,4)
        quote(*sys.argv[1:])
