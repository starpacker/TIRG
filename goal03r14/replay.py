import sys,os,subprocess
from pathlib import Path
d=Path(__file__).resolve().parent
for file in [d.parent/'goal03r13'/'couple.py',d/'proof.py',d/'physics.py',d/'independent.py']+([d/'screen.py',d/'matrix.py'] if '--full' in sys.argv else []):
 print('RUN',file.name,flush=True)
 subprocess.run([sys.executable,'-B',str(file)],env=dict(os.environ,PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'),check=True)
print('03R.14 replay passed. INCONCLUSIVE')
