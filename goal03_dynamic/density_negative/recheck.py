"""Second arithmetic: split both vectors, multiply the symmetric lower triangle by radix."""
from pathlib import Path
from math import isqrt,ceil
from fractions import Fraction as F
from hashlib import sha256
import sys,json,numpy as np
root=Path(__file__).resolve().parents[1]
def data(x):return json.loads((root/(x+'.json')).read_bytes())
def verify(space):
    raw=space/'mat'
    meta=data('density_high/exact')
    side=7959
    A=np.memmap(raw,dtype='<i8',mode='r',shape=(side,side))
    assert sha256(A).hexdigest()==meta['matrix_sha256']
    names=['density_project','density_negative']
    x=np.array([data(t+'/solution')for t in names],dtype=np.int64).T
    B=1<<23
    assert x.shape==(side,2) and side*B*B<2**62
    assert np.abs(x).max()<B**3
    digits=[x%B,(x//B)%B,x//(B*B)]
    y=np.zeros_like(x,dtype=object)
    for i in range(0,side,96):
        # Use both contributions of each strict subdiagonal once.
        m=np.array(A[i:i+96],copy=True)
        assert np.abs(m).max()<B*B
        for j,row in enumerate(m,i):
            assert not np.any(row[j+1:])
        stop=i+len(m)
        for a,lo in enumerate([m%B,m//B]):
            for l,z in enumerate(digits):
                y[i:stop]+=(lo@z).astype(object)*B**(a+l)
            for j,row in enumerate(lo,i):row[j]=0
            for l,z in enumerate(digits):
                y+=(lo.T@z[i:stop]).astype(object)*B**(a+l)
    out={}
    level=1<<40
    for j,n in enumerate(names):
        obs=data(n+'/inverse')
        v=x[:,j].tolist()
        w=y[:,j].tolist()
        z=data(n+'/cross')['dot']
        assert all(type(z0)is int for z0 in w)
        err=F(sum((s-10000*t)**2 for s,t in zip(z,w)),(level*10**22)**2)
        rate=F(sum(a*b for a,b in zip(v,w)),level*10**36)
        assert 0<=err<=F(obs['linear_residual'])**2 and 0<rate<=F(obs['quadratic'])
        out[n]={'residual_squared':str(err),'quadratic':str(rate)}
    return out
if __name__=='__main__':print(json.dumps(verify(Path(sys.argv[1])),indent=1))
