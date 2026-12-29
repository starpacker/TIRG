"""Check immutable receipts and independently reproduce this round offline."""
import os, subprocess, sys
from pathlib import Path
from hashlib import sha256
base=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('Assertions required')
if (base/'SHA256SUMS').exists():
    for line in (base/'SHA256SUMS').read_text().splitlines():
        h,p=line.split('  ',1)
        assert sha256((base/p).read_bytes()).hexdigest()==h,p
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(path,log,*args):
    p=base/path
    data=subprocess.check_output([sys.executable,'-B',p.name,*args],cwd=p.parent,env=env)
    assert data.strip()==(base/log).read_bytes().strip(),path
    print('PASS',path,flush=True)
for name in ['power/check','power/deep','main/algebra','main/current','main/variogram']:
    run(name+'.py',name+'.log')
run('movie/film.py','movie/replay.txt')
run('scale/verify_scale.py','scale/scale.log')
if '--prior' in sys.argv: run('r4/verify.py','prior_check.log','--prior')
print('Offline checks only. No physical sampling.')
