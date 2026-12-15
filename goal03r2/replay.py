"""Run from repo root. --full rebuilds high-order orbit data and rechecks upstream inputs."""
from pathlib import Path
import os,sys,subprocess
root=Path(__file__).resolve().parents[1]
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1')
def run(name):
 print('RUN',name,flush=True)
 subprocess.run([sys.executable,'-B',name],cwd=root,env=env,check=True)
for name in ['even','gram','clocks','validation','archivecheck','marginal']:run('goal03r2/'+name+'.py')
if '--full' in sys.argv:
 for path in ['research023/independent','research240/verify','research240/filter','research308/fix','research306/moment','research340/final','goal03r/forward','research336/test']:run(path+'.py')
 if '--cold' in sys.argv:
  import tempfile,shutil
  temp=tempfile.TemporaryDirectory()
  old=root
  root=Path(temp.name)
  for name in ('research259','research263','research264','research265','research267','goal03r','goal03r2'):
   (root/name).mkdir()
   for src in (old/name).glob('*.py'):shutil.copyfile(src,root/name/src.name)
  shutil.copyfile(old/'goal03r2/extended.npz',root/'goal03r2/extended.npz')
 if not all((root/p).exists() for p in ['research264/tmp5.npz','research265/tmp6.npz']+['research267/tmp'+s+'.npz' for s in 'RDE']):run('research267/build.py')
 run('goal03r2/joint.py')
 run('goal03r2/extended.py')
print('Replay OK. Reopening not certified.')
