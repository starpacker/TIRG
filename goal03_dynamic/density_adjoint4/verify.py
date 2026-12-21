"""Verify the stored ordered-word trial and optional full spectral calculation."""
from pathlib import Path
import subprocess,sys,tempfile,os
here=Path(__file__).resolve().parent
def call(*args):
    env=os.environ.copy()
    for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:env[key]='1'
    subprocess.run([sys.executable,'-B','-X','utf8',*map(str,args)],env=env,check=True)
def matrix(band):
    call(here/'certificate.py',band)
    call(here/'bound.py',band)
if __name__=='__main__':
    call(here/'residual.py')
    call(here/'witness.py')
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-certified-')as temp:
            call('-c',"from pathlib import Path;import sys;sys.path.insert(0,sys.argv[1]);import verify;verify.large(Path(sys.argv[2]))",here.parent/'density_high',temp)
            matrix(temp)
    elif '--reuse'in sys.argv:matrix(Path(sys.argv[sys.argv.index('--reuse')+1]))
    else:print('Wick tests only. Use --reuse BAND or --full for the signed certificate.')
