"""Historical 283 row. Its gate condition is unsupported. Use gate_lift/restored.py.
Inputs are T4 RMS residuals in units of 1e-9. Kappa, if supplied, is in nats.
"""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'visible/common'))
import functional
from functional import p,R,rr,iv
def checked():
    for s in (here/'freeze.sha256').read_text('ascii').splitlines():
        h,f=s.split()
        assert sha256((here/f).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==h,f
def quote(even,odd,kappa=None,*,high_only=False):
    raise RuntimeError("Retired 283 gate. Use goal03r3/gate_lift/restored.py")
def _archived_quote(even,odd,kappa=None,*,high_only=False):
    checked()
    print('Conditional on chain.py and the corrected Gibbs events. See proof.md.')
    u=p.static()
    cost=functional.transfer(p.prior.residual(even,odd))[0]
    d=p.barrier()
    x=rr(u)+R('.000581498')+cost+d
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
