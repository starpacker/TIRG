"""python -X utf8 -B goal03r19/replay.py [--full]"""
import os,subprocess,sys
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
base=Path(__file__).resolve().parent
def call(item):
    print('running',item,flush=True)
    subprocess.run([sys.executable,'-X','utf8','-B',*item.split()],cwd=base,check=True)
if __name__=='__main__':
    for item in ['bridge.py','quad.py','check.py','circle.py','joint.py 256 32','diag.py 256 4.5','conf.py','gate.py','one.py','hit.py','late.py']:
        call(item)
    if '--full' in sys.argv:
        call('hit.py --clocks')
        call('run.py 8')
    if '--kernels' not in sys.argv:call('cert.py')
