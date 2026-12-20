"""Analytic checks. No trajectory inputs. Fractions treat CSV decimal strings as exact."""
import csv
from fractions import Fraction as F
from itertools import product
import json
from math import factorial, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def up(x):  # rational enclosure
    y = F(x) * 10**30
    return F(isqrt(y.numerator // y.denominator) + 1, 10**15)


def down(x):
    return up(x) - F(1, 10**15)


def check():
    q = [1+9*t for e in product(range(-3,4), repeat=3)
         if (t := sum(k*k for k in e)) <= 9]
    assert len(q) == 123
    tr = sum(F(1,r) for r in q)
    assert 4 < tr < F('4.168')
    h, g, refusal = F('.001'), F('.02'), F('.008767')
    A = 16*h*g*g*F(5,3)*119**2
    error = h*up(F('2.084')) + up(refusal*(2*h+h*h*F('48.084')))
    assert error < F('.005682')
    a = F('1.5')
    area = sum((-1)**k*a**(2*k+1)/(factorial(k)*(2*k+1)) for k in range(16))
    assert area > F('.856')
    norm = down(2*h)*(F('.856')-a*A/2) - up(20)*error
    lam = F('.000060')
    assert norm > 0 and norm*norm > lam
    src = ROOT/'goal03r4_next'
    v = json.loads((src/'baseline.json').read_bytes(),parse_float=F)['development']['camera_noise']
    v = [r-F('3e-18') for r in v]  # audit.py compares both calibrations to 2e-18
    nu = [v[j] for j in (0,2,1,1)]
    coeff = {}
    with (HERE.parent/'ou_weights.csv').open(encoding='utf8') as stream:
        for i,j,k,l,w in list(csv.reader(stream))[1:]:
            coeff[tuple(map(int,(i,j,k,l)))] = F(w)
    rev = lambda i,j,k,l: (4-i,4-j,4-l,4-k)
    assert len(coeff) == 375
    w = {t:(z-coeff[rev(*t)])/2 for t,z in coeff.items()}
    groups = {}
    for t in w:
        groups.setdefault(tuple(u-min(t) for u in t),[]).append(t)
    assert len(groups)==215
    shifts = [tuple(u-min(rev(*t)) for u in rev(*t)) for t in groups]
    assert sum(t==s for t,s in zip(groups,shifts))==3
    assert sum(t==rev(*t) for t in w)==3
    shift = {t:sum(w[u] for u in G)/len(G) for G in groups.values() for t in G}
    D0 = v[0]*v[2]*v[1]**2/2
    D = {t:D0*(1+(t[2]==t[3])) for t in w}
    W = {t:D[t]*(1+lam*sum(1/r for r in nu)) for t in w}
    Wmix = {t:D[t]*(1+lam*sum(1/r for i,r in enumerate(nu)
              if len(set(t[:i]+t[i+1:]))>=2)) if len(set(t))>=2 else 0 for t in w}
    sq = lambda c,B:sum(c[t]**2*B[t] for t in c)
    dist2 = sq(shift,Wmix)
    r = F(json.loads((src/'fifth_bounds.json').read_bytes())['joint']['channels']['A']['residual_upper'])
    assert down(dist2) > F('.0030707')
    assert down(dist2*r) > F('.00010295')
    assert sq(w,W) > F('.0000105')
    # B has distinct modes and times may repeat.
    tuples_B = list(product(range(5),repeat=3))
    shifts_B = [t for t in tuples_B if min(t)==0]
    assert len(tuples_B)==125 and sum(t==(2,2,2) for t in tuples_B)==1
    assert len(shifts_B)==61 and sum(tuple(max(t)-x for x in t)==t for t in shifts_B)==1
    D_B = v[0]*v[1]*v[2]/2
    W_B = D_B*(1+lam*sum(1/r for r in v))
    return dict(kind='analytic lower bounds, endpoint radius conditional as in fifth_bounds',
                trace=float(tr), action_mean_upper=float(A), step_error_upper=float(error),
                clean_mode_covariance_eigenvalue_lower=float(lam),
                A_raw_odd_dimension=186,A_shift_invariant_odd_dimension=106,
                B_raw_odd_dimension=62,B_shift_invariant_odd_dimension=30,
                A_diagonal_min=float(D0), A_diagonal_with_third_min=float(min(W.values())),
                B_diagonal=float(D_B), B_diagonal_with_second=float(W_B),
                A_max_raw_weight_even_contamination=float(max(abs(coeff[t]-w[t]) for t in w)),
                A_pure_noise_variance_lower=float(sq(w,D)),A_odd_variance_lower=float(sq(w,W)),
                A_distance_to_nuisance_lower=float(down(dist2)),
                radius_squared_for_ball_only=str(r), A_ball_support_lower=float(down(dist2*r)),
                actual_interacting_leakage=None, actual_interacting_mean=None)


if __name__ == '__main__':
    print(json.dumps(check(),indent=2))
