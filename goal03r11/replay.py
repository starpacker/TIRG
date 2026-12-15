from pathlib import Path
import numpy as np
import os,sys,subprocess,tempfile,shutil
here=Path(__file__).resolve().parent
root=here.parent
def run(p):
 print('RUN',p.name,flush=True)
 subprocess.run([sys.executable,'-B',str(p)],cwd=root,check=True,env=dict(os.environ,PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
run(here/'limit.py')
run(here/'second.py')
run(here/'independent.py')
run(here/'diagnostic.py')
if '--full' in sys.argv:
 if not all((root/p).exists() for p in ['research264/tmp5.npz','research265/tmp6.npz']+['research267/tmp'+s+'.npz' for s in 'RDE']):run(root/'research267/build.py')
 with tempfile.TemporaryDirectory(dir=root) as w:
  tmp=Path(w)
  for p in here.glob('*.py'):shutil.copyfile(p,tmp/p.name)
  for p in ['link','split','balance','diagnostic']:run(tmp/(p+'.py'))
  for p in ['link','hist','curves','ratio']:
   d=np.load(tmp/(p+'.npz'))
   ref=np.load(here/(p+'.npz'))
   assert d.files==ref.files
   for k in d.files:np.testing.assert_allclose(d[k],ref[k],rtol=1e-7,atol=1e-9)
   d.close();ref.close()
if '--ritz' in sys.argv:run(here/'high.py')
print('03R.11 checks passed. INCONCLUSIVE')
