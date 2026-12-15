"""Quick verification or full diagnostic regeneration in a temporary directory."""
import os,sys,subprocess,shutil,tempfile
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
def run(name,*args):
 print('RUN',name.name,*args,flush=True)
 subprocess.run([sys.executable,'-B',str(name),*args],check=True,env=dict(os.environ,PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
run(here/'verify.py')
run(here/'divcheck.py')
run(here/'probe.py')
if '--full' in sys.argv:
 with tempfile.TemporaryDirectory(dir=here.parent) as w:
  tmp=Path(w)
  for p in here.glob('*.py'):shutil.copyfile(p,tmp/p.name)
  run(tmp/'hessian.py')
  run(tmp/'trial.py','120')
  run(tmp/'envelope.py','100')
  run(tmp/'sample.py','1200')
  for p in here.glob('*.npz'):
   with np.load(p) as a,np.load(tmp/p.name) as b:
    for key in a.files:
     np.testing.assert_allclose(a[key],b[key],rtol=1e-6,atol=1e-9)
from probe import forcing,L
with np.load(here/'sample.npz') as d:
 y=d['y']
 assert np.isfinite(y).all() and len(y)==1200
 print('min, mean, max')
 for s in (y.min(0),y.mean(0),y.max(0)):print(s)
 price=.00165*(y[:,3]+y[:,4])-y[:,6]
 print('center, estimated price, estimated upper, sample sd',float(forcing(L[3])),price.mean(),float(forcing(L[3]))+price.mean(),price.std(ddof=1))
 print('Diagnostic only. INCONCLUSIVE')
