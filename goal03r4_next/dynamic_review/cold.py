"""Independent static replay of the 16 designated historical Gibbs blocks and exact cell counts."""
from pathlib import Path
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import numpy as np
from scipy.fft import fftn,ifftn
from hashlib import sha256
import time
root=Path(__file__).resolve().parents[2]
P=np.array([p for p in product(range(-3,4),repeat=3) if sum(t*t for t in p)<=9])
K=(9*P*P).sum(1)
index=(slice(None),*P.T)
seen=[(1,0,0),(1,1,0),(1,2,0),(2,1,0)]
hid=np.array([tuple(p) not in seen and tuple(-p) not in seen for p in P])
edges=np.array([500,550,600,625,675,725,784,875,961,1120,1296,1450])
assert hid.sum()==115 and K[61]==0 and hid[61]
def inverse(x):
    z=np.zeros((len(x),14,14,14),dtype=complex)
    z[index]=x
    return ifftn(z,axes=(1,2,3),norm='forward',workers=1).real
def coeff(x):return fftn(x,axes=(1,2,3),norm='forward',workers=1)[index]
def norm(x):return np.einsum('ij,ij->i',x,x.conj()).real
def eligible(x,g):
    p=(norm(x)*.092**4/16000<2e-8-1e-11)
    X2=coeff(g*g);X2[:,61]-=3.36
    F=coeff(sum(inverse(x*(3j*d))**2 for d in P.T));F[:,61]-=114.
    price=lambda v:1e-7*(1.0002*norm(F-v*X2)+5001*(.092**3/.12)**2)
    T=np.maximum(price(1.48),price(2.28))
    y=F[:,hid];z=X2[:,hid]
    h=norm(z)
    v=np.einsum('ij,ij->i',y,z.conj()).real
    b=np.clip(v/h,1.48,2.28)
    # direct completion of the square for a check separate from the archived projection
    u=norm(y)-2*b*v+b*b*h
    A=1e-7*np.maximum(0,np.sqrt(u)-.092**3/.12)**2
    valid=p&(A>.75*T+1e-9)
    return (valid[:,None]&(T[:,None]>edges[:-1]*1e-6+1e-9)&(T[:,None]<edges[1:]*1e-6-1e-9))
def block(j):
    cpu=time.process_time()
    n=16384
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([73861531865131907804922639,j])))
    counts=np.zeros(11,dtype=np.int64)
    rows=0;gap=1.;tot=0
    while rows<n:
        z=rng.standard_normal((1024,123))
        coin=rng.random(1024)
        p=z[:,:61]+1j*z[:,62:]
        X=np.column_stack((p,np.sqrt(2)*z[:,61],p[:,::-1].conj()))/np.sqrt(2*(K+1.6))
        tot+=1024
        for a in range(0,1024,128):
            x=X[a:a+128]
            g=inverse(x)
            accept=np.exp(-np.mean((g*g)**2,axis=(1,2,3))/24+.3*norm(x)-.54)-coin[a:a+128]
            gap=min(gap,float(np.min(np.abs(accept))))
            assert gap>1e-12
            ix=np.flatnonzero(accept>0)[:n-rows]
            if len(ix):
                counts+=eligible(x[ix],g[ix]).sum(0)
                rows+=len(ix)
    return j,tot,gap,counts,time.process_time()-cpu
def run():
    start=time.perf_counter();cpu=0
    src=root/'goal03r4_next/a_dynamic/counts.txt'
    counts=[[int(i) for i in row.split()[-11:]] for row in src.read_text(encoding='utf8').splitlines() if row.startswith('block ')]
    assert len(counts)==16
    with np.load(root/'goal03r3/gibbs_fix/fields_512.npz') as ar:tot=ar['total']
    with ProcessPoolExecutor(max_workers=4) as pool:
        for j,num,g,z,secs in pool.map(block,range(16)):
            assert num==tot[j] and np.array_equal(z,counts[j])
            print('block',j,num,g,*z,flush=True)
            cpu+=secs
    print('reproduced all cells and stop lengths; wall, block CPU',time.perf_counter()-start,cpu)
if __name__=='__main__':
    assert __debug__
    run()
