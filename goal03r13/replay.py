from pathlib import Path
import subprocess,sys,os
d=Path(__file__).resolve().parent
for script in ['exact','couple','powers','orthogonal','shell','physics','validation']+(['projection'] if '--full' in sys.argv else []):
 print('RUN',script,flush=True)
 subprocess.run([sys.executable,'-B',str(d/(script+'.py'))],check=True,env=dict(os.environ,PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1'))
print('03R.13 passed numerical and rational checks, phase INCONCLUSIVE')
