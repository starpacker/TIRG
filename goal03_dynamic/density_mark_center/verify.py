"""Run the center, camera and mass certificates against an existing 144-band."""
from pathlib import Path
import subprocess,sys,os
here=Path(__file__).resolve().parent
def call(name,*args):
    env={**os.environ,'OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1','OMP_NUM_THREADS':'1'}
    subprocess.run([sys.executable,'-B','-X','utf8',str(here/(name+'.py')),*args],env=env,check=True)
if __name__=='__main__':
    call('audit')
    if len(sys.argv)==2:
        for name in ['fixed','check','mass','mass_check','camera','camera_check']:call(name,sys.argv[1])
    else:
        assert len(sys.argv)==1
        print('Wick checks only. Supply the path to the 144-band for the spectral certificate.')
