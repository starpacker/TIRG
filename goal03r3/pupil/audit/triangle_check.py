"""Read-only check on the stored T4 and pre-transfer directional price."""
from fractions import Fraction as F
import coupled
from coupled import R,rr
from centered import occupation
def check(cold=False):
    # Fractions of the discrete component replay, not a new integration.
    e=F('0.000132441733382')
    o=F('0.000261850750913')
    stop=F(10665949530442796403899932853683994300781405,
           5708990770823839524233143877797980545530986496)
    print('given T4, pre-transfer mean',e,o,stop,flush=True)
    N=coupled.n48(e,o,False)
    q,r,_=occupation(N)
    test=[coupled.radius(N,i) for i in range(17)]
    assert abs(test[0]-q)<R('1e-37') and abs(test[-1]-r)<R('1e-37')
    print('fractional window endpoints',*map(float,(test[0],test[-1])),flush=True)
    true=coupled.price(e,o,rr(stop),True,cold)
    from polar import refined_detail
    drift,debit,extra=coupled.rounded(False)
    old=coupled.estimate(drift,extra,*refined_detail())
    assert true[1]<old
    print('uncoupled second',old)
    print('KL replay, independent scalar comparison', (2*((rr(stop)-debit)/250)**2/true[1]).a)
if __name__=='__main__':
    import sys
    check('--cold' in sys.argv)
