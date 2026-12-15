from pathlib import Path
import os,sys,shutil,tempfile,subprocess
import numpy as np
here=Path(__file__).resolve().parent
root=here.parent
full='--full' in sys.argv
def run(p,*args):
 print('RUN',p.name,*args,flush=True)
 subprocess.run([sys.executable,'-B',str(p),*args],cwd=root,check=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1'))
with tempfile.TemporaryDirectory(dir=root) as tmp:
 w=Path(tmp)
 for p in here.glob('*.py'):shutil.copyfile(p,w/p.name)
 run(w/'signs.py')
 if full:
  if not all((root/p).exists() for p in ['research264/tmp5.npz','research265/tmp6.npz']+['research267/tmp'+s+'.npz' for s in 'RDE']):run(root/'research267/build.py')
  run(w/'visible.py')
  run(w/'merge.py')
  run(w/'merge.py','--joint')
 else:
  for name in ('visible.npz','joint.npz','cost.npz'):shutil.copyfile(here/name,w/name)
 for k in ('camera','mix','interval','contact'):run(w/(k+'.py'))
 for p in here.glob('*.npz'):
  with np.load(w/p.name) as x,np.load(p) as y:
   for k in y.files:
    np.testing.assert_allclose(x[k],y[k],atol=max(abs(y[k]).max(),1e-28)*1e-9,rtol=1e-6)
 y=np.load(w/'visible.npz')['y']
 for k in ('cost','joint'):
  with np.load(w/(k+'.npz')) as v:
   r=np.linalg.norm(np.array([np.sqrt(v[j][:,0].sum()) for j in ('7','8')])+v['tail'])
   amp=abs(y[3] if k=='cost' else y@v['direction'])
   print(k,'norm, break even',r,amp/r)
   assert amp/r>(19.32 if k=='cost' else 23.72)
 print('03R.8 replay passed. Full =',full,'INCONCLUSIVE')
