"""PSD proposal only. Control the central action under the unchanged capped H."""
from pathlib import Path
import os,sys
from concurrent.futures import ProcessPoolExecutor
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
here=Path(__file__).resolve().parent
old=here.parents[2]/'goal03r3/timeblock'
sys.path.insert(0,str(old))
import design as D,numpy as np
def solve(k):
    D.c=np.cosh(k/3200)-1
    D.s=np.sinh(k/3200)
    D.R[:]=np.array([.11264,.23703])**2
    D.V[:]=[5.12243,.90313]
    D.A[:]=[.93,.92]
    D.here=here
    D.inputs=lambda:np.load(old/'proposal.npz')['x']
    name=f'proposal_{k}.npz'
    assert not (here/name).exists()
    from contextlib import redirect_stdout
    with (here/f'proposal_{k}.txt').open('w',encoding='utf-8',newline='\n') as f:
        with redirect_stdout(f):D.solve(name)
    print('generated',k,flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=4) as pool:
        list(pool.map(solve,map(int,sys.argv[1:])))
