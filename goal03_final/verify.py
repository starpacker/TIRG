"""Read-only replay, no physical draws. Default needs no git history."""
from pathlib import Path
import subprocess
import sys
import os
import json
import hashlib
import tempfile
import math

base = Path(__file__).resolve().parent
root = base.parent
env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1',
           NUMEXPR_NUM_THREADS='1', PYTHONUTF8='1')
assert __debug__ and not env.get('PYTHONOPTIMIZE')


def run(rel, *args):
    return subprocess.check_output([sys.executable,'-B','-X','utf8',str(rel),*args],
            cwd=root, env=env).decode('utf8').replace('\r\n','\n')


def compare(x, y):
    if isinstance(y, dict):
        assert x.keys()==y.keys()
        for k in y:
            compare(x[k], y[k])
    elif type(y) is float:
        assert math.isclose(x,y,abs_tol=2e-9,rel_tol=2e-8),(x,y)
    else:
        assert x==y, (x,y)


def check(full):
    for rel in ('control','certificate','moments','independent/check','shape/physical'):
        ref = {'independent/check':'independent/results'}.get(rel,rel)
        x = run(base/(rel+'.py'))
        assert json.loads(x)==json.loads((base/(ref+'.json')).read_bytes())
        print(rel,'matched',flush=True)
    if full:
        with tempfile.TemporaryDirectory(prefix='tirg-shape-') as tmp:
            import numpy as np
            csv = Path(tmp)/'ou.csv'
            text = run(root/'TIRG_shape_check.py','--weights',str(csv))
            assert 'Gaussian and finite checks passed' in text
            load = lambda f:np.loadtxt(f, delimiter=',', skiprows=1)
            u,v = load(csv), load(base/'ou_weights.csv')
            assert u.shape==v.shape==(375,5) and np.array_equal(u[:,:4],v[:,:4])
            assert np.max(abs(u[:,4]-v[:,4]))<1e-5
            print('OU weight max abs change',np.max(abs(u-v)),flush=True)
        compare(json.loads(run(base/'shape/independent.py')),
                json.loads((base/'shape/independent.json').read_bytes()))
        print('independent OU passed',flush=True)
        old = root/'goal03r4_next'
        assert 'matched development audit' in run(old/'audit.py','--hashes','--verify')
        s = run(old/'fifth_suite.py')
        if s.strip()!=(base/'fifth.txt').read_text('utf8').strip():
            raise AssertionError('Prior replay text changed. Inspect full fifth_suite.py output.')
        print('archive + fifth matched',flush=True)
        assert json.loads(run(base/'transfer/replay.py','--full'))==json.loads(
            (base/'transfer/results.json').read_bytes())
        print('transfer + upstream checks matched',flush=True)


def manifest():
    files = (base/'SHA256SUMS').read_text('utf8').splitlines()
    for line in files:
        digest, name = line.split('  ',1)
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==digest,name
    print(len(files),'file hashes matched',flush=True)


if __name__=='__main__':
    assert sys.argv[1:] in ([],['--full'],['--hashes'])
    if sys.argv[1:]==['--hashes']:
        manifest()
    else:
        check('--full' in sys.argv)
