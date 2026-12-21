"""Read-only diagnostic checks. --full requires density_all_pre/cache_end.py outputs."""
from pathlib import Path
import os,sys,subprocess,json
import numpy as np
here=Path(__file__).resolve().parent
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(name,*args):
    subprocess.run([sys.executable,'-B','-X','utf8',str(here/(name+'.py')),*args],check=True)
def check():
    p=json.loads((here/'pilot3.json').read_bytes())
    q=json.loads((here.parent/'density_all_pre/profile.json').read_bytes())['linear']
    for j,i in enumerate('acd'):
        for a,b in [('separate','separate_abs'),('pairs','pair_abs'),('merged','merged_abs'),('signed','pair_signed')]:
            assert abs(p[i]['1'][a]-q[b][j])<5e-10
    for k in ('joint','rest','moved'):run(k,'--fast')
    run('test')
if __name__=='__main__':
    check()
    if '--algebra'in sys.argv or '--full'in sys.argv:run('algebra')
    if '--full'in sys.argv:
        for k in ('sweep','joint','account','rest','moved'):run(k)
    print('OK')
