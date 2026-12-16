"""Replay the two frozen static tests, deterministic transfers and cap costs."""
import sys
from fractions import Fraction as F
from hashlib import sha256
import numpy as np
import tube_price as t
import pairs as m
import order4 as o

def hashes():
    for manifest in ('freeze.sha256','main_freeze.sha256'):
        for line in (m.here/manifest).read_text().splitlines():
            ref,source=line.split()
            data=(m.here/source).read_bytes()
            assert ref in {sha256(b).hexdigest().upper()
                           for b in (data,data.replace(b'\r\n',b'\n'))},source
    print('frozen files OK')

def integrity(data,n):
    h=data['sha'].tolist()
    assert len(h)==len(set(h))==n
    assert all(len(v)==64 and int(v,16)>=0 for v in h)

def main_bounds():
    with np.load(m.here/'main.npz') as data:
        integrity(data,m.nc)
        # |guarded, unambiguous price| <= .51 c implies |log|<1.
        # Ambiguous rows are charged at c and have |log|<4.
        # Bound the sum of absolute values before any int64 reduction.
        peak=np.maximum(abs(data['mx']),abs(data['mn']))
        assert np.all(peak<m.caps/2)
        print('peak relative to cap',np.max(peak/m.caps,axis=0))
        worst=0
        for bad,lo in zip(data['bad'],data['lo']):
            bad=int(bad)
            assert 0<=bad<=m.BMAIN
            bound=(m.BMAIN+3*bad)*m.scale
            assert all(abs(int(x))<=bound for x in lo)
            worst=max(worst,bound)
        print('int64 absolute sum bound',worst)
        assert worst<2**63
    result=m.bounds()
    assert min(result)>=0
    return result

def up(z):
    x=np.nextafter(float(z.b),np.inf)
    assert o.rr(F(float(x)))>=z
    return float(x)

def combine():
    hashes()
    main=main_bounds()
    if '--main' in sys.argv:return
    with np.load(m.here/'upper.npz') as data:
        integrity(data,m.SIZE)
        top=data['top']
        assert np.isfinite(top).all() and np.min(top)>=0 and np.all(np.diff(top,axis=0)<=0)
    base=t.prices(top)
    better=t.tubeprices(top)
    o.checks()
    risk=len(m.grids)*2*len(m.ranks)*o.iv.exp(-m.Lrisk)+2*o.iv.exp(-m.Ltest)
    print('additional risk',up(risk))
    assert risk<o.R('.000436')
    square=[a+min(b,c) for a,b,c in zip(main,base,better)]
    rms=[o.iv.sqrt(o.rr(v)) for v in square]
    print('T4 squared odd even',*(up(o.rr(x)) for x in square))
    print('T4 RMS odd even',*(up(x) for x in rms))
    for D in (None,F('.8'),F('.9'),F(1)):
        delta=o.price(D)
        print('RMS odd even',D,*(up(x+delta) for x in rms))

if __name__=='__main__':combine()
