"""Floating orientation LP proposal only."""
from sharp import *
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from scipy.sparse import csr_matrix
from scipy.optimize import linprog
def search(C,Q,full=True):
    nc,nq=len(C),len(Q)
    E=np.zeros((nc,nq*3+1))
    Z=np.zeros((nq,nq*3+1))
    for j,(p,q) in enumerate(Q.items()):
        for i,z in enumerate(p):
            for k in z:E[k,3*j+i]+=q/(2*C[k])
        Z[j,3*j:3*j+3]=1
    E[:,-1]=-1
    c=np.zeros(nq*3+1)
    c[-1]=1
    r=linprog(c,A_ub=csr_matrix(E),b_ub=np.zeros(nc),A_eq=csr_matrix(Z),b_eq=np.ones(nq),method='highs-ds',
              options=dict(primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1.e-10))
    print(r.success,r.fun,(E@r.x).max(),(E@r.x).min(),r.nit)
    # Refine on the same active face, preserving row sums exactly up to fp error.
    x=r.x[:-1].reshape(-1,3).copy()
    x[x<1e-10]=0
    x=x/np.sum(x,axis=1,keepdims=True)
    k=np.argmax(x,axis=1)
    row,j=np.nonzero((x>0)&(np.arange(3)[None,:]!=k[:,None]))
    G=E[:,:-1]
    M=G[:,3*row+j]-G[:,3*row+k[row]]
    D=sum(Q.values())/sum(C.values())
    for i in range(3 if full else 0):
        y,*_=np.linalg.lstsq(M,D-G@x.ravel(),rcond=1e-12)
        np.add.at(x,(row,j),y)
        np.add.at(x,(row,k[row]),-y)
    print('refine',x.min(),(G@x.ravel()).max(),(G@x.ravel()).min(),M.shape)
    if not full:
        x=np.maximum(0,r.x[:-1].reshape(-1,3))
    assert x.min()>=0
    w=np.maximum(0,np.rint(x*10**17)).astype(np.int64)
    np.savetxt(Path(__file__).with_name('weights.design.tsv' if full else 'missing.design.tsv'),w,fmt='%d',delimiter='\t')
if __name__=='__main__':
    import sharp
    search(*data())
    j=sharp.S.index((0,0,0))
    del sharp.A[j],sharp.S[j]
    search(*data(),full=False)
