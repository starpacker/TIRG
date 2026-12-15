from pathlib import Path
import os,sys,shutil,tempfile,subprocess
import numpy as np
here=Path(__file__).resolve().parent
root=here.parent
full='--full' in sys.argv
def run(p):
 print('RUN',p.name,flush=True)
 subprocess.run([sys.executable,'-B',str(p)],cwd=root,check=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1'))
with tempfile.TemporaryDirectory(dir=root) as tmp:
 w=Path(tmp)
 for p in here.glob('*.py'):shutil.copyfile(p,w/p.name)
 run(w/'scalar.py')
 run(w/'exact.py')
 for k in (3,4):
  name=f'poly{k}.npz'
  np.testing.assert_array_equal(np.load(w/name)['A'],np.load(here/name)['A'])
 run(w/'bernstein.py')
 if full:
  if not all((root/p).exists() for p in ['research264/tmp5.npz','research265/tmp6.npz']+['research267/tmp'+s+'.npz' for s in 'RDE']):run(root/'research267/build.py')
  for k in ('cross','conditional','envelope','fit','six'):run(w/(k+'.py'))
  for k in (3,4,5):
   name=f'curve{k}.npz'
   np.testing.assert_allclose(np.load(w/name)['U'],np.load(here/name)['U'],rtol=1e-7,atol=1e-9)
 print('03R.10 replay passed. Full =',full,'INCONCLUSIVE')
