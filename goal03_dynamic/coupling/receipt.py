"""Check existing stationary comparison receipts. No random draws or path inputs."""
from pathlib import Path
import hashlib
import json
import sys
import os
for key in ['OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS']:
    os.environ[key] = '1'
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT/'goal03r21'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check():
    assert __debug__
    # The eight published digests were for LF source, independent of checkout CRLF.
    rows = (INPUT/'freeze.sha256').read_text().splitlines()
    for line in rows:
        expected, name = line.split()
        raw = (INPUT/name).read_bytes().replace(b'\r\n', b'\n')
        assert hashlib.sha256(raw).hexdigest() == expected
    assert len(rows) == 8
    src = INPUT/'static.npy'
    sha = digest(src)
    assert sha == '73b9b76ecb342657418d1a127586a0ad92937d76473718a4a3f1c1f9cfb6ecbf'
    assert 'static.npy '+sha in (INPUT/'validation.txt').read_text(encoding='utf-8')
    M = np.load(src, allow_pickle=False)
    assert M.dtype == np.float64 and M.shape == (320*512,19)
    assert np.isfinite(M).all() and (M[:,6:16] >= 0).all()
    assert (M[:,6] <= M[:,13]+2.e-6).all()
    # Rayleigh quotient and Weyl sanity checks. M >= D.
    delta = M[:,17]-M[:,16]
    assert (delta > .8/83.974-2.e-6).all() and (delta < .8/2.974+2.e-6).all()
    assert (M[:,18] < M[:,16]+1/2.974+2.e-6).all()
    # The setup imports fast modules from multiple generations. Verify which
    # one actually supplies the mean, precision and noise. Do not call setup().
    sys.path.insert(0, str(INPUT))
    import evaluate as ev
    origins = {k:Path(sys.modules[k].__file__).resolve().relative_to(ROOT).as_posix()
               for k in ['fast','mixed','probe','matrix','hess','price','force','diss']}
    assert origins['mixed']=='goal03r15/mixed.py' and origins['fast']=='goal03r16/fast.py'
    assert ev.di.gsample is sys.modules['mixed'].gsample
    assert ev.di.fast_noise is sys.modules['fast'].fast_noise
    assert ev.force.di is ev.di
    assert np.array_equal(ev.di.mean, .824*np.eye(123)[61])
    assert np.array_equal(ev.di.q,2.974+9*(ev.di.u**2).sum(1))
    assert np.array_equal(ev.di.u,-ev.di.u[::-1]) and (ev.di.u[61]==0).all()
    return dict(source='goal03r21/static.npy', sha256=sha, shape=M.shape,
                frozen_files=len(rows), modules=origins,
                columns_zero_based={'6':'op(N)', '7..12':'R Z-shift powers 0..5',
                '13..15':'HS(N) Z-shift powers 0..2',
                '16..18':'whitened minima M,M+.8I,D+I'},
                conditional='Independent Gaussian input and absolute column errors <=1e-6 required',
                no_new_draws=True, recomputed_samples=0, consistency=True)


if __name__=='__main__':
    print(json.dumps(check(),indent=2))
