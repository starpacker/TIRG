"""Recheck the stored event. With --full regenerate all 32 parts and compare."""
from pathlib import Path
import subprocess,os,sys
here=Path(__file__).resolve().parent
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1')
def run(name,*args):
 print('RUN',name,*args,flush=True)
 subprocess.run([sys.executable,'-X','utf8','-B',str(here/name),*args],check=True,env=env)
if __name__=='__main__':
 run('wick.py','--point')
 run('shiftconst.py')
 run('coarse.py')
 run('top.py')
 run('fast.py')
 run('../goal03r6/curl.py')
 run('../goal03r13/couple.py')
 if '--full' in sys.argv:run('population.py','4','--redo')
 run('budget.py')
 run('independent.py')
 run('spacing.py')
