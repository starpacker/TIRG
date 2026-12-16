"""Independent static lower-tail test for E_pi |f|^{-2}. No proposal or path."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np,hashlib
from scipy import fft
from pathlib import Path
from itertools import product
base=Path(__file__).resolve().parent
wave=np.array([p for p in product(range(-3,4),repeat=3) if sum(t*t for t in p)<=9])
K=9*(wave*wave).sum(1)
Q=K+1.6
seed=1922512345621
N=262144
def field(r,n):
    z=r.normal(size=(n,123))
    return np.column_stack(((z[:,:61]+1j*z[:,62:])/np.sqrt(2),z[:,61],(z[:,:61][:,::-1]-1j*z[:,62:][:,::-1])/np.sqrt(2)))/np.sqrt(Q)
def score(x):
    I=tuple(wave.T)
    def space(a):
        v=np.zeros((len(a),13,13,13),complex)
        v[(slice(None),*I)]=a
        return fft.ifftn(v,axes=(1,2,3),norm='forward').real
    def spec(v):return fft.fftn(v,axes=(1,2,3),norm='forward')[(slice(None),*I)]
    X=space(x)
    sq=X*X
    w=np.exp((.3*sq-sq*sq/24).mean((1,2,3)))
    f=.01*(2*spec(X*space(K*x))-K*spec(sq))
    check=.02*((abs(x)**2)@K)
    assert np.max(abs(f[:,61]-check))<1.e-11
    return w/(abs(f)**2).sum(1)
def run():
    assert hashlib.sha256(Path(__file__).read_bytes()).hexdigest() in (base/'inverse.md').read_text('utf-8-sig')
    rng=np.random.default_rng(seed)
    rows=[];dig=[]
    for j in range(64):
        y=np.concatenate([score(field(rng,128)) for k in range(32)])
        assert np.max(y)<100
        rows.append(np.ceil((y+1.e-9)*2**32).astype(np.int64).sum())
        dig.append(hashlib.sha256(y.tobytes()).hexdigest())
    out=''.join('%d,%d,%s\n'%(i,x,s) for i,(x,s) in enumerate(zip(rows,dig)))
    dest=base/'inverse.csv'
    if dest.exists():
        a=np.loadtxt(dest,delimiter=',',usecols=(0,1),dtype=np.int64)
        assert abs(a[:,1]-rows).max()<128
    else:dest.write_bytes(out.encode('ascii'))
    print('upper raw',sum(rows)/2**32/N)
if __name__=='__main__':run()
