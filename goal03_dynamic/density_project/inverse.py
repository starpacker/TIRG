"""Inverse action bounded by a rational trial and a proven global pivot margin."""
from cross import *
import numpy as np
from math import ceil
Y=10**18
def matrix(space):
    exact=read('density_high/exact')
    meta=read('density_high/checked')['source']
    n=meta['n']
    m=np.memmap(space/'mat',dtype='<i8',mode='r',shape=(n,n))
    assert hashlib.sha256(m).hexdigest()==exact['matrix_sha256']
    return m
def proposal(space):
    from scipy.linalg.lapack import dposv
    c=read('density_project/cross')['dot']
    rhs=np.array([v/(Q*W)for v in c],dtype='float64')
    G=np.array(matrix(space),dtype='float64',order='F')
    G/=Q
    factor,x,info=dposv(G,rhs,lower=1,overwrite_a=1,overwrite_b=1)
    assert not info
    return [round(float(v)*Y) for v in x]
def verify(space):
    M=matrix(space)
    x=read('density_project/solution')
    v=read('density_project/cross')
    n=len(M)
    assert len(x)==n==len(v['dot']) and all(type(z)is int for z in x)
    z=np.asarray(x,dtype=object)
    output=[]
    for i in range(0,n,32):
        # product.c emits only the lower triangle.
        block=np.array(M[i:i+32],copy=True)
        for r,row in enumerate(block,i):
            assert not row[r+1:].any()
            row[r+1:]=M[r+1:,r]
        batch=(block.astype(object)@z).tolist()
        assert all(type(q)is int for q in batch)
        output.extend(batch)
    residual=[c*Y-j*W for c,j in zip(v['dot'],output)]
    r=sqrt(F(sum(t*t for t in residual),(W*Q*Y)**2))
    quad=F(sum(a*b for a,b in zip(output,x)),Q*Y**2)
    assert quad>=0
    return dict(linear_residual=up(r),quadratic=up(quad))
if __name__=='__main__':
    method=proposal if '--solve' in sys.argv else verify
    print(json.dumps(method(Path(sys.argv[1])),indent=1))
