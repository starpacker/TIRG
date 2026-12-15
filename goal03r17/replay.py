"""Use only stored calibration arrays. No trajectories or confirmation data."""
import sys,os,subprocess
from pathlib import Path
here=Path(__file__).resolve().parent
for p in ['research198/means.py','research198/mom.py','research198/check.py','research198/cont.py','research283/check.py','goal03r17/validate.py','goal03r17/roc.py']:
 print('RUN',p,flush=True)
 subprocess.run([sys.executable,'-X','utf8','-B',str(here.parent/p)],check=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
