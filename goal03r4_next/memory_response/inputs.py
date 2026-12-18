"""Only existing pre-48 quadratic residual charges. No static sampling."""
import os,sys
from pathlib import Path
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
src=Path(__file__).resolve().parents[1]/'b_time'
sys.path.insert(0,str(src))
from b_inputs import forms,F,hull,prior,R
def price():
    d=forms.charge((F(839,10**9),F(1356,10**9)))
    for j in (0,1):
        v=hull(d,F(0),j)
        print(j,v)
        assert v<R(('6.97628544e-7','3.141107333e-6')[j])
    print('N48',prior.radius('.55',d)(48))
    prior.rebase.guard()
if __name__=='__main__':price()
