"""Population outer bounds for the two-record kernel. No trajectory generation."""
import itertools
import json
import math
import re
from decimal import Decimal, getcontext
from fractions import Fraction as F
from pathlib import Path
from mpmath import iv
from mpmath.libmp import to_rational

here = Path(__file__).resolve().parent
src = here.parent / 'goal03r4_next'
iv.dps = 60
getcontext().prec = 80
R, exp, ln, sqrt = iv.mpf, iv.exp, iv.log, iv.sqrt
assert __debug__


def edge(x, high=False):
    z = F(*to_rational(x._mpi_[int(high)]))
    k = 10**24
    a = -(-z.numerator*k // z.denominator) if high else z.numerator*k // z.denominator
    return format(Decimal(a)/Decimal(k), 'f')


def up(x):
    return edge(x, True)


def interval(a, b):
    return [edge(a), up(b)]


def load(n):
    return json.loads((src/n).read_text('utf8'), parse_float=str)


def setup():
    base = load('baseline.json')['development']
    assert base['files_checked'] == 23
    # Include the archived calibration comparison tolerance.
    v = [R(s) + R(['-3e-18', '3e-18']) for s in base['camera_noise']]
    q = (10, 19, 46)
    modes = [1+9*r for k in itertools.product(range(-3, 4), repeat=3)
             if (r := sum(x*x for x in k)) <= 9]
    assert len(modes) == 123
    h = R('.001')
    t = sum(R(1)/k for k in modes)
    d0 = R(64)*h*R('.02')**2/4 * 5*(123-t)**2/3
    assert d0 < R('.16')
    # First frame, then unit-determinant differences. Each mode has 2 real legs.
    first = [1+1/(j*s) for j, s in zip(q, v)]
    diff = [2+4*(2*h+h*h*(j+t/2))/s for j, s in zip(q, v)]
    entropy = 15 + sum(map(ln, first)) + 4*sum(map(ln, diff))
    assert entropy < 72
    # Peak bound for a passive six-real-coordinate marginal.
    t6 = sum(1/(k+R('.6')) for k in modes)
    ratio = exp(R('.54')-R('.3')*t6+t6*t6/8)
    tv = R('6.422e-9')
    s = (src/'b_time/transfer.txt').read_text('utf8')
    assert R(re.search(r'TV and physical readout fee \[[^,]+, ([\d.]+)\]', s)[1]) < tv
    overlap = ratio*exp(R('1.1'))*math.prod((j+R('.6'))*s for j,s in zip(q,v))*(R(4)/5)**3+2*tv
    assert overlap < R('4e-6')
    # Uniform inequality after retardation by B=10, dimension 30.
    b = R(10)
    c = 30 / R(2**15*math.factorial(15))**(R(1)/30)
    u = entropy + d0
    factor = c*exp(-d0-(u+b)/30)/sqrt(2*(u+b))
    return overlap, factor, dict(trace_Q_inverse=up(t), reverse_reference_KL_upper=up(d0),
        reference_entropy_plus_log_peak_upper=up(entropy), E_passive_U_upper=up(u),
        first_variances_upper=list(map(up,first)), successive_variances_upper=list(map(up,diff)),
        passive_density_ratio_max=up(ratio), H055_TV_upper=up(tv),
        overlap_upper=up(overlap), E_refresh_probability_upper=up(overlap/2**15),
        geometric_factor_lower=edge(factor))


def slope(a,b):
    return ln(a)+2*ln(b)


def account():
    loss, factor, costs = setup()
    old = load('fifth_bounds.json')
    joint = old['joint']
    data, arms = {}, {}
    width_budget = ln(R(10))/R('7.2')
    equal = exp(width_budget/3)
    for arm,z in joint['channels'].items():
        m, s = map(R, (z['trial']['observable_mean_lower'], z['trial']['observable_second_upper']))
        lo,hi = map(R,z['I'])
        q = R(z['Q_upper'])
        k = m*m/s
        assert 0 < k < q < hi/2
        # s here is a second-moment upper. Scale by the guaranteed m/s.
        # Lf <= 4 sqrt(q E f^2) - 2 E f^2, increasing for E f^2 <= k.
        lf_max = 4*sqrt(q*k)-2*k
        assert 2*k <= lf_max <= 2*q
        cc = [interval(1-loss*(1+j/R(2**15))-lf_max/2, 1-k) for j in range(17)]
        gap = lo*(equal-1)
        arms[arm] = dict(I_h=z['I'], trial=z['trial'], scale=interval(m/s,m/s),
            Q_upper=up(q), Lf=interval(2*k,lf_max), C0_through_C16=cc,
            example_max_width=edge(gap), example_RMS_limit_if_no_other_cost=edge(sqrt(gap/2)),
            example_fourth_limit_if_no_other_cost=edge(gap/129),
            independent_restarts_delta_02_necessary_ceiling=math.ceil(F('.72')/F(z['I'][1])))
        data[arm] = lo,hi,q,k,lf_max
    a,A,Q,_,ma = data['A']
    b,B,S,_,mb = data['B']
    w = slope(A/a,B/b)
    assert abs(w-R(joint['contrast']['width'])) < R('1e-50')
    d = R(old['support_upper'])
    w0 = slope((A-R('3.0061')*d)/a,(B-R('3.01')*d)/b)
    width = dict(R=interval(ln(a)-2*ln(B),ln(A)-2*ln(b)), W_R=interval(w,w),
        W_no_shared_item_arithmetic=interval(w0,w0),
        OLS_equal_five_decade_halfwidth=up(R('1.2')*w/ln(10)),
        illustration_only=dict(W_boundary=edge(width_budget),equal_ratio=edge(equal)),
        if_old_upper_and_best_possible_Lf_from_Q_only=edge(slope(A/(2*Q),B/(2*S))),
        if_old_upper_and_best_possible_Lf_for_two_fixed_trials=edge(slope(A/ma,B/mb)))
    table = {}
    for n in [0,1,2,4,8]:
        # Any polynomial, even if its moments and tuning are exact.
        floor2 = factor*(1/R((n+1)**2)-exp(R(-10)))-loss
        floor4 = factor*(1/R((2*n+1)**2)-exp(R(-10)))-2*loss
        if n == 0:
            floor2, floor4 = 1-loss, (1-loss)**2
        assert floor2 > 0 and 129*floor4 > B
        raw = 2*floor2+129*floor4
        # Uniform bounds for the specific witness p(t)=t^n.
        v2 = 1-loss*(1+2*n/R(2**15))
        v4 = v2*v2
        by_arm = {}
        for arm,(_,hi,q,k,lmax) in data.items():
            residual = 2*(floor2-q) if floor2>q else R(0)
            gross = residual + 129*floor4
            # Necessary coefficient size for any chance of beating the previous upper.
            need = (1-loss-sqrt(hi/2))/(loss/R(2**15))
            need_mh = (1-loss-sqrt(hi/2))/(4*loss)
            by_arm[arm] = dict(uniform_gap_lower=edge(gross),
                monomial_residual_squared=interval(v2-lmax/2,1-k),
                monomial_charged_gap=interval(2*v2-lmax+129*v4,131-2*k+R('1.8e-16')),
                necessary_sum_j_abs_cj_to_beat_old_upper=edge(need) if n else None,
                necessary_for_prior_independence_MH=edge(need_mh) if n else None)
        width_min = slope(raw/(2*Q),raw/(2*S))
        table[n] = dict(any_p_second_lower=edge(floor2),any_p_fourth_lower=edge(floor4),
            any_p_fourth_charge_lower=edge(129*floor4), raw_upper_expression_min=edge(raw),
            raw_positive_Lf_width_min=edge(width_min), monomial_second=interval(v2,R(1)),
            monomial_fourth=interval(v4,R(1)), arms=by_arm)
    return dict(law='M1 discrete startup, de-gained and whitened. Whole-sign A. Fixed-sign B.',
        decision='FAIL specified refresh and degree <=8; critical claim INCONCLUSIVE',
        prices_are_not_KL_lower_bounds=True, geometry=costs, trials=arms, contrast=width,
        degrees=table)


if __name__ == '__main__':
    print(json.dumps(account(),indent=2))
