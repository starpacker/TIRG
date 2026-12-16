"""Compression of the exact two-defect representation for the A quartet."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import numpy as np
from itertools import product
import sys
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'curl'),str(root/'bridge')]
from calibration import idx,both,anti,operator,k as sq
from exact import weights
from scipy.linalg import null_space
kinds=np.array(list(product(range(2),range(2),range(3))))
assert np.all(kinds@np.array([6,3,1])==np.arange(12))
subset=np.array([[i,j,l>=1,l>=2] for i,j,l in kinds],bool)
lam=.06+.94*np.where(subset,1-.001*(9*sq+2.67),1).prod(1)
pairs=[(i,j) for i in range(1,11) for j in range(1,11) if np.all(kinds[i]+kinds[j]<=kinds[-1])]
levels=len(pairs)
T,S=np.array(pairs).T
M=11-T-S
ends=np.array([pairs.index((j,i)) for i,j in pairs])
keep=T<S
rset=np.arange(16)
def coefficients():
    raw=np.zeros((len(both),16,16,levels))
    A=(4*both[:,None,:]>rset[None,:,None])@np.array([6,3,1,1])
    d=lam[11-A]
    e=lam[A]
    prefix=np.column_stack([np.ones(len(A)),d.cumprod(1)[:,:-1]])
    suffix=np.column_stack([e[:,::-1].cumprod(1)[:,::-1][:,1:],np.ones(len(A))])
    ind=np.arange(len(A))
    lut=np.zeros((12,12),int)
    lut[T,S]=np.arange(len(T))
    for s in range(15):
        for r in range(s+1,16):
            t,u=11-A[:,s],A[:,r]
            raw[ind,s,r,lut[t,u]]=prefix[:,s]*suffix[:,r]*(t!=0)*(u!=0)
    return anti(raw)
def project():
    Z=null_space(operator(.94).T,rcond=1e-10)
    return Z
def list_filters():
    vals=[np.array(list(map(float,weights(f)))) for f in ('weights.txt','steady.txt','joint.txt')]
    return np.stack(vals)
if __name__=='__main__':
    print('labels',pairs)
    W=list_filters()
    R=coefficients()
    Z=project()
    H=R.sum((1,2))
    assert abs(H+H[:,ends]).max()<1.e-12
    print('singular all pairs',np.linalg.svd(Z.T@H[:,keep],compute_uv=False))
    Y=W@H[:,keep]
    print('filters',Y.round(3))
    adj=np.array([(s,s+1) for s in range(15)])
    G=np.sum([R[:,s,r] for s,r in adj],0)
    print('adjacent',np.round(W@G[:,keep],3))
    print('same gap max',max(abs(W@R[:,s,r]).max() for s in range(16) for r in range(s+1,16) if s//4==r//4))
