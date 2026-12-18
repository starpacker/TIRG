"""D_v quote with the sequential sign certificate.
Input and output conventions match ../restored.py.
"""
from flow import flow,restored,sys,R,iv
from restored import F,rr,p,functional
def quote(even,odd,kappa=None,*,high_only=False):
    assert __debug__
    flow()
    u=rr(p.static())
    cost=functional.transfer(p.prior.residual(even,odd))[0]
    d=p.barrier()
    delta=((u+cost+d+R('.000544970'))/(1-iv.exp(-R('1.37')))).b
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
