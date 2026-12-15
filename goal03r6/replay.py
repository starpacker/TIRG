from pathlib import Path
import os,sys,shutil,tempfile,subprocess
import numpy as np
here=Path(__file__).resolve().parent
root=here.parent
full='--full' in sys.argv
def run(path,*args):
 print('RUN',path.name,*args,flush=True)
 subprocess.run([sys.executable,'-B',str(path),*args],cwd=root,check=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1'))
with tempfile.TemporaryDirectory(dir=root) as tmp:
 w=Path(tmp)
 for p in here.glob('*.py'):shutil.copyfile(p,w/p.name)
 run(root/'research202/shell.py')
 run(w/'curl.py')
 run(root/'goal03r5/minor.py')
 if full:
  if not all((root/p).exists() for p in ['research264/tmp5.npz','research265/tmp6.npz']+['research267/tmp'+s+'.npz' for s in 'RDE']):run(root/'research267/build.py')
  run(w/'lift.py','0','1')
  for name in ('current','channels','high','pair','tail','poisson','merged'):run(w/(name+'.py'))
 else:
  for pat in ('*.npy','*.npz'):
   for p in here.glob(pat):shutil.copyfile(p,w/p.name)
 run(w/'report.py','0','1')
 run(w/'views.py')
 run(w/'check.py',*(() if full else ('--gram-only',)))
 run(w/'validation.py')
 if full:
  for p in here.glob('*.npy'):
   np.testing.assert_allclose(np.load(w/p.name),np.load(p),atol=2e-16,rtol=1e-7)
  for p in here.glob('*.npz'):
   with np.load(w/p.name) as x,np.load(p) as y:
    for k in y.files:
     if y[k].dtype.kind in 'iu': np.testing.assert_array_equal(x[k],y[k])
     else:np.testing.assert_allclose(x[k],y[k],atol=max(abs(y[k]).max(),1e-30)*1e-7,rtol=1e-6)
 print('03R.6 replay passed, full =',full,'INCONCLUSIVE',flush=True)
