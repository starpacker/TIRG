"""Audit final published direction intervals directly from scalar inputs.

    python -B -X utf8 goal03_final/transfer/replay.py [--full]

--full also re-verifies stored static controls and tail premises.
No physical trajectories or new draws.  Writes stdout only.
"""
import hashlib
import json
import os
import re
import subprocess
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from pathlib import Path

os.environ['OPENBLAS_NUM_THREADS'] = os.environ['OMP_NUM_THREADS'] = '1'
from mpmath import iv
from mpmath.libmp import to_rational

getcontext().prec = 80
iv.dps = 66
R = iv.mpf
root = Path(__file__).resolve().parents[2]
p3, p4 = root / 'goal03r3', root / 'goal03r4_next'
hashes = {}


def read(p):
    b = p.read_bytes().replace(b'\r\n', b'\n')
    hashes[p.relative_to(root).as_posix()] = hashlib.sha256(b).hexdigest()
    return b.decode('utf8')


def load(p):
    return json.loads(read(p), parse_float=str)


def r(q):
    v = F(q)
    return R(v.numerator) / v.denominator


def round_out(x, digits, upper=True):
    if isinstance(x, (F, D)):
        z = F(x)
    else:
        z = F(*to_rational(x._mpi_[int(upper)]))
    d = 10**digits
    n = (-((-z.numerator * d) // z.denominator) if upper else (z.numerator * d // z.denominator))
    return D(n) / D(d)


def run(path, *extra):
    proc = subprocess.run([sys.executable, '-B', '-X', 'utf8', path, *extra], cwd=root,
                          check=True, capture_output=True, encoding='utf8')
    return proc.stdout


def kappa():
    def charge(name, n, rate, count):
        rows = [json.loads(s) for s in read(p4 / 'gauge' / (name + '.jsonl')).splitlines()]
        assert [v['j'] for v in rows] == list(range(count))
        assert len(set(v['sha256'] for v in rows)) == count
        y = R(sum(v['total'] for v in rows)) / (1 << 44)
        return r(round_out((1 - iv.exp((y - R('8.6')) / n)) / r(rate), 18, rate > 0))
    cost = charge('static_exact', 2**23, F('.999') / 233, 512)
    cost += charge('fullgate', 2**26, F('.999') / 2070, 512)
    cost -= charge('aligned', 2**17, F(-3), 128)
    arr = [row.split() for row in read(p4 / 'dynamic_review/prefix.tsv').splitlines()[1:]]
    assert [int(row[0]) for row in arr] == list(range(48, 65))
    v = [R(int(row[1])) / 10**12 for row in arr[:-1]]
    t = R(int(arr[-1][2])) / 10**18
    e = R('.001370161')
    beta = R('.00175') * sum(R('.992')**i for i in range(16))
    y = R('2.2') * (1 + beta) * (v[0] + R('.000458092'))**2
    y += sum((x + e)**2 for x in v) / 60 + 4 * (sum(v) / 16 + e)**2 / R('4.6')
    y += (cost + R('.00004')) / R('.62632568') + r(round_out(iv.exp(-15), 18))
    tv = r(round_out(t * (1 + iv.log(2 / t)), 19))
    return round_out(y / 12 + tv, 14)


def discrete(q):
    y = load(p4 / 'upper_a/price.json')
    j = load(p4 / 'joint_fiber/price.json')
    a = (R('7.72') - R(y['integral']['total']) / 2**44) * 61 / (R('.95') * 2**24)
    a = a / R('1.2929168') + R(y['integral']['tail'])
    a += sum(R(y['propagation'][s]) for s in ['prep_price', 'barrier'])
    a += R('.000262754')
    scale = 1 / (1 - iv.exp(R('-1.37')))
    dv = r(round_out(a * scale, 15))
    z = re.search(r'^dynamic upper (\S+)', read(p4 / 'a_dynamic/multi_quote.txt'), re.M).group(1)
    d = round_out(dv - (R('.000262754') - R(z)) * scale, 17)
    k = kappa()
    assert d == D(q['support_upper']) and k == D(q['B_drive_information_upper'])
    u = scale * R(j['S_upper'])
    tail = R('.00007526458')
    U = {'A': R('3.0061') * (r(d) + R('1.07') * u) + R('1.03901') * tail,
         'B': R('3.01') * (r(d) + R('2.74') * u) + R('4.59') * r(k) +
              R('1.22') * tail + R(j['components']['fixed_tail'])}
    trials = {}
    js = round_out(r(d) / scale + R('1.07') * R(j['S_upper']), 16)
    for ch in 'AB':
        entry = q['joint']['channels'][ch]
        m, s, clip = [F(entry['trial'][key]) for key in ('observable_mean_lower', 'observable_second_upper', 'clip')]
        if ch == 'A':
            source = json.loads(read(p4 / 'a_lower/layer/quote_layer.txt').split('receipt ')[-1])
            assert F(source['mean']) >= m and F(source['second']) <= s and clip == 6
        else:
            # Inherited signed lower receipt, printed extra digits only a consistency check.
            source = read(p4 / 'b_time/price.txt').strip().splitlines()[-1]
            assert F(source.split('decrease ')[1].split()[1]) > m == F('9.0156193733e-6')
            second = R('3.671213586e-6')
            second += R('.109208278596424') * iv.sqrt(R('1.4043612585e-5')**2 - second**2)
            second += R('3.2227038803041e-7') + R('.48')**2 * R('4.72e-12')
            assert second < r(s) and clip == F('.48')
        w = m * m / s
        lower = sum(2 * w**i / (2 * i - 1) for i in range(1, 6))
        lo, hi = map(D, entry['I'])
        assert lo == round_out(lower, 19, False) and hi == round_out(U[ch], 15)
        # Validate the upper endpoint on the direction posterior second moment.
        js_ch = js + (k if ch == 'B' else 0)
        assert js_ch == D(entry['JS_upper'])
        cap = D(entry['Q_upper'])
        assert cap / 2 + cap**2 / 12 + cap**3 / 30 > js_ch
        assert F(cap) >= w and m * clip < s
        trials[ch] = {'I': [lo, hi], 'L_f_min': round_out(2 * w, 24, False),
                      'L_f_max': 2 * cap, 'Q_max': cap, 'scale_fraction': str(m / s)}
    base = D('.009438448')
    add = sum(map(D, ('.00045', '.000409', '.0005', '.000164296275', '1.4e-13', '.000553', '.000274654')))
    risk = base + add
    assert risk == D(q['joint']['failure_union_upper'])
    return trials, risk


def log_tail():
    levels = {int(t): R(b) for t, b in re.findall(
        r'passive t, negative log, round (\d+) [\d.]+ ([\d.]+)', read(p3 / 'stacked_clock/intervals.txt'))}
    assert levels[10] > R('92.8') and levels[36] > R('225.69')
    first = (iv.sqrt(R('225.69') - iv.log(113)) - iv.sqrt(R('38.4')))**2
    assert first > 75
    assert 128 * 300 * iv.exp(-60) * R('1.079')**64 < R('1e-18')
    h = iv.exp(-(iv.sqrt(R('92.8') - iv.log(2)) - iv.sqrt(10))**2)
    excess = R('1e-18') + R('28.4') * h
    g = iv.sqrt(20) * iv.exp(-R(41)**2 / 40) / iv.sqrt(2 * iv.pi) / (1 + R(41)**2 / 20)
    total = 4 * (excess + iv.sqrt(2 * h * excess) + g) / 3 + 4 * excess + iv.exp(-42) / 3 + iv.exp(-122)
    assert total < R('1.8e-16')
    return {'scope': 'I_h_start only, both arms, true unexpanded path',
            'cap': 122, 'hit_upper': round_out(h, 24), 'excess_upper': round_out(excess, 24),
            'log_tail_upper': round_out(total, 23), 'allowed': D('1.8e-16')}


def continuous(prior, full):
    # The start pricing runs the original certified deterministic interpolation in isolation.
    if full:
        for path in ('goal03r3/gate_fix/chain.py', 'goal03r3/gate_fix/low.py',
                     'goal03r3/stacked_clock/local_gate.py', 'goal03r3/start_fix/posterior.py'):
            run(path)
    s = run('goal03r3/start_fix/transfer.py')
    for key in 'AB':
        ends = re.search(r'continuous ' + key + r' \[([\d.]+), ([\d.]+)\]', s).groups()
        assert max(map(D, ends)) < D(prior['startup_' + key][1])
    # Reprice continuous stationary upper without reading the old conclusion.
    V = R('.372') * (18 + iv.sqrt(218))**2
    M = 875 - V - 620 * iv.sqrt(R('.372') * 9 / 64)
    assert M > 333
    tail = (R('3.76') * 324 + 122)**2 * (iv.exp(R('51.964') - R('.2') * 324) +
            iv.exp(61 * iv.log(R(218) / 122) - 48))
    bad = V / (875 - V) * 256 * 29039 * 310**2 / (310**2 - 3647)**2
    ku = (3647 + tail + 4 * 29039 / M + bad) * 16 / 2500000
    assert ku < R('.026087')
    for ch in 'AB':
        assert D(prior['active_steady_' + ch][1]) == D('.026087')
        assert D(prior['startup_' + ch][0]) == 0
    assert D(prior['active_steady_A'][0]) == 0
    # Use only the conservative guard and charge its single event.
    gpath = p3 / 'cold/guard.npz'
    assert hashlib.sha256(gpath.read_bytes()).hexdigest() == '3800138b805df3b265b5738270dd0cd0e922251029475a5701b9c16beba74ed4'
    cold = json.loads(run('goal03r3/cold/check.py', str(gpath)), parse_float=str)
    data = cold['prices'][0]
    assert data == load(p3 / 'cold/checked.json')['prices'][1]
    a = D('.0029781580234566') - D('.00028050') - sum(D(data[t][1]) for t in ('cap', 'finite', 'far'))
    b = 2 * (a * D('.004'))**2 / D(data['M2'][1])
    assert a > 0 and D(prior['active_steady_B'][0]) == D('3.75156e-12') < b
    assert iv.exp(R('-9.5')) + 245 * iv.exp(-13) < R('.00063')
    assert 12808 * iv.exp(-17) < R('.000531')


def audit():
    assert __debug__ and sys.argv[1:] in ([], ['--full'])
    q = load(p4 / 'fifth_bounds.json')
    prior = load(p3 / 'CERTIFICATE.json')['continuous']
    trials, risk = discrete(q)
    tail = log_tail()
    continuous(prior, bool(sys.argv[1:]))
    out = {}
    def minus(y, x):
        return [y[0] - x[1], y[1] - x[0]]
    for ch in 'AB':
        h = trials[ch]['I']
        u = list(map(D, prior['startup_' + ch]))
        v = list(map(D, prior['active_steady_' + ch]))
        out[ch] = {'I_h_start': h, 'I_0_start': u, 'I_0_ss': v,
                   'time_step_0_start_minus_h_start': minus(u, h),
                   'initial_0_ss_minus_0_start': minus(v, u),
                   'direct_0_ss_minus_h_start': minus(v, h)}
    return dict(units='nat per five-frame movie', signed_outer_intervals=out,
                trial_discrete=trials, tail=tail, conditional_failure_union={
                    'discrete': risk, 'continuous_start_and_tail_already_in_discrete': D('.000531'),
                    'continuous_ss_B_added': D('.00063'), 'combined': risk + D('.00063')},
                conditional_on='See AUDIT.md. Static events and inherited numerical/selection guards.',
                normalized_sha256_text_inputs=hashes)


if __name__ == '__main__':
    print(json.dumps(audit(), indent=2, default=str))
