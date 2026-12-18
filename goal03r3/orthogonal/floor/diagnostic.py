"""What can removing *all* nonnegative charges do for the two fixed lower formulas?
No claims on unobserved means, the true KL or different measurements.
"""
from pathlib import Path
from fractions import Fraction as F
import json
import sys
import numpy as np
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(here.parent/'readout'))
import price as endpoint
from price import iv,R,H
iv.dps=44

def rr(x):
    v=F(x)
    return R(v.numerator)/v.denominator

def terms():
    a=endpoint.window_action.c.moments()['lag']
    b=endpoint.dirichlet.price(False)
    l=endpoint.mass.price(False)
    assert a>R('.0047357734') and b>R('4.067216e-6') and l>b and H.k>1
    print('passive terms A, B; orbit RMS and stop hinge',*[float(x.a) for x in (a,b,l,H.k)])
    endpoint.old.rebase.guard()
    return a.a,b.a

def anchors():
    d=json.loads((root/'combined.txt').read_text(encoding='utf8').splitlines()[-1])
    a=-F(d['back']['signed'])/10**6
    b=F(d['bridge']['trial'])/250
    assert 0<a<F('9.281e-6') and 0<b<F('.002494')/250
    yield 'signed anchors',a,b
    # Keep the very same archived integer logs. Optimistically remove
    # both log risks, the two positive tails, and B's arithmetic correction.
    with np.load(root/'pupil/main.npz') as ar:
        assert np.array_equal(ar['j'],np.arange(128))
        n=2**22
        sums=[sum(map(int,c)) for c in ar['lo'].T[-2:]]
        a2=max(F(t*cap,2**44*n*10**6)/F('.95') for t,cap in zip(sums,[12000,36000]))
        arith=-F(float(ar['mean'][:,2].mean()))/10**6
    with np.load(root/'weighted/mean.npz') as ar:
        assert np.array_equal(ar['j'],np.arange(32))
        v=-F(sum(map(int,ar['total'])),2**44*2**18)/F('.8')
        assert v>0
        b2=(F('.0026')-v/F('1.312916'))/250
        brith=(F('.0026')-F(float(ar['avg'].mean()))/F('1.312916'))/250
    assert a2>=a and b2>=b
    yield 'same integer logs, free risk and tails',a2,b2
    yield 'illustration only, raw arithmetic',arith,brith
    yield 'illustration only, x10 each original',10*a,10*b

def report(ua,ub,ma=None,mb=None):
    if ma is None or mb is None:ma,mb=terms()
    print('fixed upper quotes',float(ua),float(ub))
    for label,a,b in anchors():
        la=2*rr(a)**2/ma
        lb=2*rr(b)**2/mb
        wa=iv.log(rr(ua)/la)
        wb=iv.log(rr(ub)/lb)
        print(label)
        print('  abs means, ceilings for reported lower endpoints',float(a),float(b),float(la.b),float(lb.b))
        print('  floors log A, B, R',*[float(v.a) for v in (wa,wb,wa+2*wb)])
        print('  signal factors for equality at each fixed upper',*[float(iv.exp(v/2).a) for v in (wa,wb)])
        if label=='signed anchors':
            assert la<R('3.639e-8') and lb<R('4.894e-5')
        if label.startswith('same integer'):
            assert la<R('3.77e-8') and lb<R('5.1e-5')
if __name__=='__main__':
    assert __debug__
    quote=json.loads((root/'BASE_WINDOW.json').read_text(encoding='utf8'),parse_float=F)
    up=quote['conditional_population_intervals']
    report(*(up[k]['upper'] for k in 'AB'))
