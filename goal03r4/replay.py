from pathlib import Path
import sys,os,subprocess
here=Path(__file__).resolve().parent
for p in ['../goal03r3/audit/check','verify','cert','continuous','../research202/shell','steady']:
 print('running',p,flush=True)
 subprocess.run([sys.executable,'-B',str(here/(p+'.py'))],cwd=here.parent,check=True,
  env=dict(os.environ,PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
print('03R.4 checks passed. INCONCLUSIVE')
