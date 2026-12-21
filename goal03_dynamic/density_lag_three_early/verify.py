"""Rebuild only cache files in private temporary directory when requested."""
import os,sys,tempfile,subprocess
from pathlib import Path
local=Path(__file__).resolve().parent
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(name,*args):
    subprocess.run([sys.executable,'-B','-X','utf8',str(local/(name+'.py')),*args],check=True)
if __name__=='__main__':
    run('identity',*(['--time']if '--full'in sys.argv or '--time'in sys.argv else []))
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-single-')as wd:
            os.environ['TIRG_PRE_D3']=wd
            for name in ('single','budget','angles','one_more','tracer','tail','early5'):run(name)
    print('OK')
