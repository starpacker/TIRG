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
 run(w/'pairing.py')
 run(w/'stencil.py')
 if full:
  if not all((root/p).exists() for p in ['research264/tmp5.npz','research265/tmp6.npz']+['research267/tmp'+s+'.npz' for s in 'RDE']):run(root/'research267/build.py')
  for n in ('propagate','triad','connected'):run(w/(n+'.py'))
 else:
  for p in here.glob('*.npz'):
   if p.name!='stencil.npz':shutil.copyfile(p,w/p.name)
 run(w/'calibrate.py')
 for p in here.glob('*.npz'):
  with np.load(w/p.name) as x,np.load(p) as y:
   for k in y.files:
    np.testing.assert_allclose(x[k],y[k],atol=1e-14,rtol=1e-7)
 with np.load(w/'triad.npz') as t:
  a,b,c=t['pay']
  assert np.hypot(a+b,c)*11.28<abs(t['y'])
 with np.load(w/'connected.npz') as t:
  assert .45<t['mean'][1]<1.2
  for k in ('B','perp'):
   assert t[k][0].min()>0 and (t[k][0]+t[k][1]).max()<0
 print('03R.7 replay passed. Full =',full,'INCONCLUSIVE')
