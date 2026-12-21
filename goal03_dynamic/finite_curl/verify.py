"""Replay the published inequalities. --full also rebuilds the twelve same-time costs."""
from pathlib import Path
from subprocess import check_output
import json,os,sys
assert __debug__
env=dict(os.environ)
env.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
here=Path(__file__).resolve().parent
def compare(code,target,*args):
    out=check_output([sys.executable,'-B','-X','utf8',str(here/(code+'.py')),*args],env=env)
    assert json.loads(out)==json.loads((here/(target+'.json')).read_bytes())
    print(target,'OK')
if __name__=='__main__':
    if '--full' in sys.argv:compare('moments','moments','--full')
    compare('test','test')
    compare('curve','checked')
