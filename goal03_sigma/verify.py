"""Read-only replay of Goal 03.Sigma from the checked-in inputs, Python 3.10+, NumPy."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isclose
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def load(path):
    return json.loads((HERE / path).read_bytes())


def run(path, *args):
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    return subprocess.check_output([sys.executable, '-B', '-X', 'utf8', str(path), *args],
                                   cwd=ROOT, env=env).decode('utf8')


def replay(script, output):
    actual = json.loads(run(HERE / script))
    assert actual == load(output), output
    print('Exact receipt OK', output, flush=True)
    return actual


def check_float():
    # Historical floating values are diagnostics. Do not estimate rigorous error from them.
    obs = json.loads(run(HERE / 'check/diagnostics.py'))
    stored = load('check/diagnostics.json')
    assert obs['old_q42'] == stored['old_q42']
    assert len(obs['all_cases']) == 16
    for a, b in zip(obs['all_cases'], stored['all_cases']):
        assert (a['mass'], a['beta']) == (b['mass'], b['beta'])
        for k in ('absolute_difference', 'spectral_error_vs_enclosure_display',
                  'quadrature_error_vs_enclosure_display'):
            assert 0 <= a[k] < 1e-18
    x, y = (z['development'] for z in (obs, stored))
    assert x['leading_raw'] == y['leading_raw']
    for key, item in y['frozen_projection'].items():
        for field, value in item.items():
            assert isclose(x['frozen_projection'][key][field], value,
                           rel_tol=1e-8, abs_tol=1e-20)
    print('Floating diagnostics only, max raw difference', obs['max_case']['absolute_difference'],
          flush=True)


def main():
    if not __debug__ or sys.version_info < (3, 10):
        raise RuntimeError('Use Python 3.10+ without optimization')
    paths = {}
    for entry in (HERE / 'SHA256SUMS').read_text('utf8').splitlines():
        digest, name = entry.split('  ', 1)
        assert name not in paths and sha256((ROOT / name).read_bytes()).hexdigest() == digest, name
        paths[name] = digest
    print('SHA-256 OK', len(paths), flush=True)
    assert paths['TIRG_03_Sigma_check.py'] == '1edda22f9aff548038a4ecc54f55ee21c9f34194a1d25149e3ca1805f915b02d'
    markers = ['Seven archive hashes and development projections checked.',
               'Calibration only. Actual interacting remainder OPEN. Gate D NOT PASSED.']
    assert run(ROOT / 'TIRG_03_Sigma_check.py', '.').splitlines()[-2:] == markers
    print(*markers, sep='\n', flush=True)
    ref = replay('check/reference.py', 'check/reference.json')
    check_float()
    static = replay('static/check.py', 'static/receipt.json')
    assert static['source_sha256'].items() <= paths.items()
    pulse = replay('pulse/check.py', 'pulse/result.json')
    budget = replay('propagation.py', 'budget.json')
    assert budget['unchanged_information_and_signed_errors_nat'] == load('../goal03_final/error_budget.json')['physical_laws']
    m = budget['M1_checkpoint']
    test = m['necessary_far_one_sided_bill_proof']
    assert test['weight'] == pulse['last_lag_weight'] and test['split_product'] == pulse['branching']
    lo, hi = map(Q, test['normalized_half_difference'])
    assert Q(m['allowed_loss_remainder_optimistic_upper']) < Q(pulse['normalized_half_difference_lower']) <= lo <= hi
    assert Q(ref['reference']['2.974,.824']['finite'][1]) < lo
    assert m['actual_finite_signal_sign'] is None and m['new_KL_lower'] is None
    assert not budget['gate_D'] and not budget['reopen'] and not budget['confirmation_opened']
    print('Required far allowance >=', test['normalized_half_difference'][0])
    print('Optimistic allowance <=', m['allowed_loss_remainder_optimistic_upper'])
    print(budget['method'])
    print('Stationary A at fixed h:', budget['physics'], '| Gate D NOT PASSED')


if __name__ == '__main__':
    main()
