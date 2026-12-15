"""Run from repo root. --full also rebuilds prior solutions and expanded Grams."""
import subprocess,sys,os
from pathlib import Path
base=Path(__file__).resolve().parent
env=dict(os.environ,PYTHONUTF8='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
def run(p,*args):
 print('replaying',p,flush=True)
 subprocess.run([sys.executable,'-B',str(base/p),*args],cwd=base.parent,env=env,check=True)
if '--full' in sys.argv:
 run('../goal03r2/replay.py','--full')
 for k in ('precondition','budget','cross','full','seven'):run('projected/'+k+'.py')
for k in ('projected/check','projected/bounds','projected/exact','invariant/check','audit/check','angular/phase'):
 run(k+'.py')
print('03R.3 checks passed; INCONCLUSIVE')
