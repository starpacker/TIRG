"""Replay from static prices, or rebuild with --full (fresh TEMP for clean run)."""
from pathlib import Path
import os,hashlib,sys,subprocess
home=Path(__file__).resolve().parent
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
def run(f,*args):subprocess.run([sys.executable,'-X','utf8','-B',home/f,*args],check=True)
if __name__=='__main__':
    import numpy as np
    import cert
    for line in (home/'freeze.sha256').read_text().splitlines():
        sha,f=line.split()
        assert hashlib.sha256((home/f).read_bytes()).hexdigest()==sha
    if '--full' in sys.argv:
        run('evaluate.py','6')
        run('sup.py')
    for name in ['static.npy','loss.npz']:
        print(name,hashlib.sha256((home/name).read_bytes()).hexdigest(),flush=True)
    raw=np.load(home/'static.npy')
    assert raw.shape==(163840,19) and np.isfinite(raw).all()
    y=np.load(home/'loss.npz')
    cert.risks()
    gain=cert.total(y['cap'],y['rank'])
    assert gain>cert.R('.001049')
    import sup
    for j in (0,42,302):
        u=slice(512*j,512*j+512)
        np.testing.assert_allclose(sup.cap(raw[u]),y['cap'][u],rtol=1.e-8,atol=1.e-10)
    for f in ('checksup','deriv','force','tensors','edge'):
        run(f+'.py')
    print('PASS replay of conditional instantaneous B result only. Phase 03 INCONCLUSIVE.')
