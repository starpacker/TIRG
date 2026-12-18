"""Post hoc companion for the signed column. Separate assumptions and risk.
No new data. Uses the frozen two integer-log arrays; see PROOF.md.
"""
from variance import root,F,iv,R,sqrt,lower
from hashlib import sha256
import numpy as np
import json,sys
def rr(q):
    x=F(q)
    return R(x.numerator)/x.denominator

def signed(verbose=False):
    path=root/'pupil/main.npz'
    digest=sha256(path.read_bytes()).hexdigest()
    assert digest=='fec688f8693cef14d0841c1ce5f2091d67393ae7c0cf68072e6b033a830b2920'
    print('archived pupil/main.npz',digest)
    with np.load(path) as z:
        assert (z['j']==np.arange(128)).all()
        assert np.all(z['bad']==0)
        assert z['mn'][:,2].min()>-400 and z['mx'][:,2].max()<400
        n=128*32768
        lo,hi=(F(sum(map(int,w)),2**44) for w in z['lo'].T[-2:])
    assert lo==F(55032667222094083,2**44) and hi==F(18366701812173980,2**44)
    # t = .95/12000, x = t * the row with the *positive* numerical guard.
    # log(1+x) >= 3 log(1-x) - 12 log(1-x/3) on [-1/5,1).
    t=F('.95')/12000
    tol=F('.0003')+400*F('1e-7')
    assert (400+tol)*t<F('.04')
    # The original exact single row may be smaller by 2*tol. Account
    # for the reverse log through a bound on the derivative on [-.04,.04].
    total=3*lo-12*(hi+n*F('5e-12'))-n*t*2*tol/F('.96')
    main=(F(18)-total)/(t*n)
    assert main>0
    # Same *absolute* tail of a single replica, same cap, no extra test.
    tail=F('.109960')
    raw=(root/'combined.txt').read_text(encoding='utf8')
    receipt=next(line for line in raw.splitlines() if line.startswith('column cap clipped tail total 2 12000 '))
    assert F(receipt.split()[-2])+F('1e-10')<tail
    v=(main+tail)*F('1.313')/F('1.273945')
    d=json.loads((root/'combined.txt').read_text(encoding='utf8').splitlines()[-1])
    cross=F(d['back']['cross'])
    assert cross<F('2.759701')
    if verbose:
        print('integer sum sign pair, fixed cap, absolute empirical guard',float(lo),float(hi),12000,float(tol))
        print('negative clipped upper, tail, rescaled, bridge cross in 1e-6',*[float(x) for x in (main,tail,v,cross)])
        print('additional statistical risk, both original negative caps',2*iv.exp(-18))
    return rr(v+cross)*R('1e-6')
def quote(e,o):
    val,shift=lower(e,o,True)
    top=signed(True)+shift
    ratio=2*top**2/val
    print('clipped A mean upper, second lower, ceiling using the true two moments',top.b,val.a,ratio.b)
    # Exact moment-only implication via two point calibration.
    z=top/sqrt(val)
    assert z<R('.001') and sqrt(R('.005571754'))<R('2.36')
    pair=z*iv.log((1+z)/(1-z))
    print('ceiling on a distribution-free two-moment lower implication',pair.b)
    print('with a fixed .0034384722 upper, optimistic A log width alone',iv.log(R('.0034384722')/pair).a)
    assert pair<R('9.36619e-8') and ratio<R('9.36619e-8')
    assert val>R('.00349999') and top<R('1.280266e-5')
if __name__=='__main__':
    quote(*sys.argv[1:])
