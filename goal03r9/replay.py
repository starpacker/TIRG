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
 for p in here.glob('*.npz'):shutil.copyfile(p,w/p.name)
 run(w/'tail.py')
 run(w/'proof.py')
 run(w/'proof.py','--massless')
 if full:
  if not all((root/p).exists() for p in ['research264/tmp5.npz','research265/tmp6.npz']+['research267/tmp'+s+'.npz' for s in 'RDE']):run(root/'research267/build.py')
  for k in ('energy','trial','aniso','tower','small','constraint','schur','fifth'):run(w/(k+'.py'))
  run(w/'proof.py')
  run(w/'proof.py','--massless')
 print('03R.9 replay passed, full =',full,'INCONCLUSIVE')
