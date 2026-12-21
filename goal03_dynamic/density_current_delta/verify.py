"""Execute standalone readers in fresh interpreters to isolate the old solver names."""
import os,sys,subprocess
from pathlib import Path
assert __debug__
home=Path(__file__).resolve().parent
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
for args in ([],['--new']):
    for name in ['form','review','budget']+(['account','centers']if args else []):
        subprocess.run([sys.executable,'-B','-X','utf8',str(home/(name+'.py')),*args],check=True,env=env)
print('Both rows and the two joint prices verified.')
