from pathlib import Path
import os,sys,subprocess,tempfile,shutil
import numpy as np
here=Path(__file__).resolve().parent
root=here.parent
def call(p,*args):
 print('RUN',p.name,flush=True)
 subprocess.run([sys.executable,'-B',str(p),*args],cwd=root,check=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1'))
with tempfile.TemporaryDirectory(dir=root) as t:
 w=Path(t)
 for src in here.glob('*.py'):shutil.copyfile(src,w/src.name)
 for n in ('trees','filtering','select_rows','minor','contrast','finite','rank'):call(w/(n+'.py'))
 if '--full' in sys.argv:
  if not all((root/p).exists() for p in ['research264/tmp5.npz','research265/tmp6.npz']+['research267/tmp'+s+'.npz' for s in 'RDE']):call(root/'research267/build.py')
  call(w/'interacting.py','3','4')
  call(w/'slope.py')
 else:
  for p in here.glob('*.npy'):shutil.copyfile(p,w/p.name)
 call(w/'prices.py')
 call(w/'contact.py')
 for p in here.glob('*.npy'):
  np.testing.assert_allclose(np.load(w/p.name),np.load(p),atol=2e-13,rtol=1e-7)
 for p in here.glob('*.npz'):
  with np.load(w/p.name) as x,np.load(p) as y:
   for k in y.files:np.testing.assert_allclose(x[k],y[k],atol=2e-7,rtol=1e-6)
 print('03R.5 replay passed. INCONCLUSIVE',flush=True)
