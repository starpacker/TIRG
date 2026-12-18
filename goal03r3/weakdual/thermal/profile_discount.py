"""Deterministic B joint adjustments BEFORE the correlation divisor."""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from itertools import product
import sys,json
from mpmath import iv
from mpmath.libmp import to_rational
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(root/'partition_arc'))
import thermal_norm as th
assert Path(th.__file__).resolve()==root/'partition_arc/thermal_norm.py'
old=F('.61713520')
new=F('.62632568')
eps_hi=F('.000000305903')
tau=F('.014272')
def exact(x):
    if hasattr(x,'_mpi_'):return F(*to_rational(x._mpi_[1]))
    assert not isinstance(x,float)
    return F(x)
@lru_cache(None)
def verify():
    saved=iv.dps
    try:
        z=th.verify()
        K={i:9*sum(t*t for t in i) for i in product(range(-3,4),repeat=3) if sum(t*t for t in i)<=9}
        assert len(K)==123 and z>=F('1.2929168')
        assert th.rr(z)/th.det(F('1.6'),K)>th.rr(new)
        assert iv.exp(-15)<th.rr(eps_hi) and old<new
        return True
    finally:iv.dps=saved

def adjustments(orbit,verbose=True):
    """Pass the unadjusted two-profile receipt from timeblock/combine_profile.py.
    Return a dict keyed by '' and 'basic_'. Add its values once to the
    corresponding joint prices before applying correlated.correction.
    """
    assert verify() and exact(orbit['tau'])==tau
    g=exact(orbit['conjugate'])
    assert F('.0000383')<g<F('.0000384')
    out={}
    for key,base in (('',F('.0195963')),('basic_',F('.0194918'))):
        s=exact(orbit[key+'static'])
        assert base<s<base+F('.0000001')
        delta=-(1-old/new)*((1+tau)*(s-eps_hi)+g)
        assert delta<0
        out[key]=delta
        if verbose:print('profile, static incl epsilon, positive support, ratio, signed joint delta',
                key or 'focus',*[float(x) for x in (s,g,old/new,delta)])
    return out

def check():
    # Standalone rebuild of both raw upper prices and the signed conjugate support.
    sys.path[:0]=[str(here.parent/s) for s in ('focus','excess','conjugate')]
    import paired_price,reprice,support
    assert Path(support.__file__).resolve()==here.parent/'conjugate/support.py'
    assert Path(reprice.__file__).resolve()==here.parent/'excess/reprice.py'
    assert Path(paired_price.__file__).resolve()==here.parent/'focus/paired_price.py'
    assert paired_price.coefficient==F('3.4') and support.tau==tau
    basic=exact(reprice.stat())
    focus=exact(paired_price.stat())
    g=support.check()
    saved=json.loads((root/'prepared.txt').read_text(encoding='utf8').splitlines()[-1])['orbit']
    iv.dps=65
    assert g==exact(saved['conjugate']) and g>0
    for k,u in (('',focus),('basic_',basic)):
        v=exact(saved[k+'static'])
        assert th.rr(v-u)>=iv.exp(-15)
        assert abs(th.rr(v-u)-iv.exp(-15))<iv.mpf('1e-12')
    d=adjustments(saved)
    for k in ('','basic_'):print(k or 'focus',str(d[k]))
    return d
if __name__=='__main__':
    if sys.argv[1:]==['--check']:check()
    else:
        assert len(sys.argv)==1
        adjustments(json.loads((root/'prepared.txt').read_text(encoding='utf8').splitlines()[-1])['orbit'])
