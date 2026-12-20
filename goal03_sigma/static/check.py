"""Replay only the pre-existing static receipts. No sampling and no trajectories."""
import hashlib
import json
import math
import os
from fractions import Fraction as F
from pathlib import Path
import runpy
from decimal import Decimal
os.environ['OPENBLAS_NUM_THREADS'] = os.environ['OMP_NUM_THREADS'] = '1'
import numpy as np

root = Path(__file__).resolve().parents[2]
old = root / 'goal03r16'
inputs = {}


def digest(p):
    d = hashlib.sha256(p.read_bytes()).hexdigest()
    inputs[p.relative_to(root).as_posix()] = d
    return d


def ceil(a):
    return str(Decimal(math.ceil(a*10**20)).scaleb(-20))


def floor(a):
    return str(Decimal(math.floor(a*10**20)).scaleb(-20))


def sources():
    digest(old/'freeze.sha256')
    for row in (old/'freeze.sha256').read_text('ascii').splitlines():
        expected, path = row.split()
        assert digest(root/path) == expected
    for i, names in (
        (13, 'THEORY.md powers.py couple.py exact.py orthogonal.py shell.py projection.py'),
        (14, 'THEORY.md matrix.py screen.py proof.py'),
        (15, 'THEORY.md mixed.py probe.py'),
        (16, 'THEORY.md wick.md wick.py shiftconst.md shiftconst.py coarse.md coarse.py '
             'top.md top.py validation.txt spacing.md budget.py')
    ):
        for n in names.split():
            digest(root/f'goal03r{i}'/n)
    assert "r=F('2.974')" in (root/'goal03r13/exact.py').read_text('utf8')
    assert "q=bare+float(r)" in (root/'goal03r14/matrix.py').read_text('utf8')
    mix=(root/'goal03r15/mixed.py').read_text('utf8')
    assert 'z=rng.standard_normal(123)' in mix and 'pack(z)/np.sqrt(2*q)+mean' in mix
    assert 'spawn_key=(idx,)' in (old/'population.py').read_text('utf8')


def pos_exp(x):
    return sum(x**k/math.factorial(k) for k in range(90))


def tails():
    # Re-expand the positive enlargement in z = (distance - 1.6)_+.
    from numpy.polynomial import Polynomial as Poly
    s = F('1.6')
    u = Poly([s, F(1)])
    w = u*F('.83') + u**2*F('.034')
    v = u*F('.4') + u**2*F('.0201')
    h = F('.02')*F('2.029')*81
    change = ((h+F('.095')*F('47.974'))*u + F('2.43')*w
              + (F('5.2')+w)*w/6 + 3*(F('1.30')+v)*v)
    square = (F('9.5')+change-change(F(0)))**2
    assert F('1.6')/F('.96')*square(F(0)) < 151
    def moment(x,k):
        return F('.399')*math.factorial(k)/pos_exp(x*x/2)/x**(k+1)
    cy = F('1.6')/F('.96')*sum(c*moment(F('4.4'),i)
                               for i,c in enumerate(square.coef) if i)
    ch = 4*h**3*moment(F(6),3)*120**2/27
    cp = F('1.125')/(4*135*F('.96')**2)
    rho = (1+1/F('.6'))/(F('.96')*F('.64')**2)
    cr = F('.00068')
    assert cr**2 * 27*72 > 4*rho**3 * F('.000832')**2
    # These coefficients are inherited analytic bounds, not fitted from y.
    txt = (old/'validation.txt').read_text('utf8')
    assert all(v in txt for v in ('0.006323302661','0.000537059878','0.000831286737'))
    bound = (F('6.114')+(F('8.27')*F('.006324')+F('13.7')*F('.000538'))/F('.1581'))**4
    assert bound<1800 and F('.1581')**2<F('.025')
    pair=lambda i,j:sum(math.comb(i,k)*math.comb(j,k)*math.comb(2*k,k)
                        for k in range(min(i,j)+1))
    assert sum(pair(i,j) for i in range(5) for j in range(5))<F('6.114')**4
    assert pair(5,5)<F('8.27')**4 and pair(6,6)<F('13.7')**4
    return {'P':cp,'R':cr,'Y':cy,'D':ch}


def audit():
    assert __debug__
    sources()
    w = runpy.run_path(str(old/'wick.py'))
    tr,cross = w['constants']()
    lam = F('.00165')
    base = w['c0']+lam*tr-cross
    target = F('.0224832761477611')
    assert -base/lam > target
    scale = 2**38
    n = bad = p2 = total = peak = 0
    for j in range(32):
        path = old/'raw'/f'part{j:02d}.npz'
        digest(path)
        with np.load(path, allow_pickle=False) as blob:
            y = blob['y']
            assert y.shape==(10000,3) and np.isfinite(y).all() and np.min(y)>=0
            # Dyadic upwards rounding uses a different grid from the original.
            assert y[:,:2].max()<2 and len(y)*2*scale<2**63
            jbar, pbar = np.ceil(scale*y[:,:2]).astype(np.int64).sum(axis=0)
            total += int(jbar)
            peak = max(peak, math.ceil(scale*y[:,0].max()))
            p2 += int(pbar)
            n += len(y)
            if j<2:
                c = blob['center']
                assert c.shape==(10000,6) and np.isfinite(c).all()
                margins=np.column_stack(([2.6,.83,.65,.4]-c[:,:4],c[:,4:]))
                bad += int((margins.min(axis=1) < .0001).sum())
    assert n==320000 and bad==1
    # P(Bin(20000, 1/400)<=1)<1/1100<exp(-7). Mills lower for q=2.8.
    assert 1100*399**19999*(399+20000)<400**20000
    q = F('2.8')
    z = q**2/2
    assert F('.3989')*q/(1+q**2) > (pos_exp(z)+2*z**90/math.factorial(90))/400
    p = F(p2,n*scale)+F('.000001')
    assert p<F('.025') and n*(1-p/F('.025'))**2>14*1800
    cap = F(359,n)*(7 + F(total,359*scale-peak))
    extra = tails()
    bound = cap+sum(extra.values())
    assert bound<F('.017932761')
    t = lam*(bound-target)
    assert t < -F('.00000750') and 3/pos_exp(F(7))<F('.002736')
    # Radial drift, real conjugate shells and sensor eighth moments.
    assert F(1,6)-F('.09')**2/4 > F('.16')
    r4=F(127*123)/F('.16')**2
    values=list(map(F,('3.31','3.04','2.79')))
    assert F('.0472')**8 > 24*F('.001')**4
    for val,count in zip(values,(6,12,24)):
        assert (val-F('.0472'))**8 * 8*count > r4
    norm = F(475,12)*math.prod(values)*values[1]
    assert norm<3400
    return dict(status='conditional static bound only; original n=320000, no new nodes',
                n=n, bad_centers=bad, gate_risk_upper='0.002736', p2_guarded_upper=ceil(p),
                base_upper=ceil(base), cap_upper=ceil(cap), tails_upper={k:ceil(v) for k,v in extra.items()},
                supremum_upper=ceil(bound), triad_upper=ceil(t), K00_lower=floor(-F('.72')*t),
                inherited_floor_used='0.0000054', radial_fourth_upper=ceil(r4),
                O_RMS_upper=ceil(norm), source_sha256=inputs)


if __name__=='__main__':
    import contextlib, io
    with contextlib.redirect_stdout(io.StringIO()):
        result = audit()
    print(json.dumps(result,indent=2))
