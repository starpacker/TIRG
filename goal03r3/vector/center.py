"""Static quadratic direction. No Markov candidates, trajectories or observations."""
import os
for name in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np,sys,hashlib,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import kernel
base=Path(__file__).resolve().parent
K=kernel.K
q=K+2.67
a=1-.001*q
Q=K+1.6
def field(r,n):
    t=r.normal(size=(n,123))
    return np.column_stack(((t[:,:61]+1j*t[:,62:])/np.sqrt(2),t[:,61],(t[:,:61][:,::-1]-1j*t[:,62:][:,::-1])/np.sqrt(2)))
def inner(x,y):return (x.conj()*y).real.sum(1)
def norm(x):return inner(x,x)
def evaluate(x,y,fn):
    U,V,ell,G,H,F,J,dx,dy,J0=fn(x,y)
    D=dy/a
    v=.0005*norm(Q*x-G+F)
    v0=.0005*norm(Q*x-G)
    w=np.exp(.3*norm(x)-U)
    keep=(24*U<=6**4+1.e-5)
    t=w*keep
    alpha=np.exp(np.minimum(0.,ell))
    a1=inner(F,D)-.92
    a0=inner(F,dx)-.92
    b0=-inner(dy,(G-q*x)/a+H-q*y)
    b1=inner(J0,D-dx)
    d0=2*inner(J0,dx)
    r=alpha*(a1+b0)+(1-alpha)*a0
    # Permit both sides at gate uncertainty. Inflate all upper squares.
    po=np.maximum(np.where(ell>=-1.e-8,r*r,0),np.where(ell<=1.e-8,(r+alpha*b1)**2,0))
    co=np.where(ell<=1.e-8,(alpha*d0)**2,0)
    # Smooth signed pair test, direction of the bound is lower.
    score=alpha*a1+(1-alpha)*a0
    arg=.003*w*score
    # Mean here uses the full domain. The analytic proof subtracts the t>6 part.
    return np.column_stack([
      norm(dx)**2,(norm(dx)-1)**2,norm(D-dx)**2,
      (a1+b0)**2,(a1+b0+b1)**2,a0**2,d0**2,norm(J-J0),
      w*norm(dx),t*po*np.exp(np.minimum(v,24)),t*co*np.exp(np.minimum(v0,24)),
      t*np.expm1(np.minimum(v,24)),np.log1p(arg+.5*arg**2),a1**2,
      # Diagnostics only
      w,ell,alpha,inner(F,dx),inner(W*x,dx),U])
W=q*(1+1/a)
seed=809432654815
N=2**21
nb=256
rows=N//nb
batch=128
def run(n):
    for row in (base/'freeze.sha256').read_text('ascii').splitlines():
        sha,f=row.split()
        assert hashlib.sha256((base/f).read_bytes()).hexdigest()==sha
    tmp,fn=kernel.prepare()
    begin=time.monotonic()
    (base/'parts').mkdir(exist_ok=True)
    def work(j):
        out=base/'parts'/('v%03d.npz'%j)
        if out.exists():return j
        r=np.random.default_rng(np.random.SeedSequence(seed,spawn_key=(j,)))
        Y=[]
        for _ in range(rows//batch):
            x=field(r,batch)/np.sqrt(Q)
            y=(1-.001*Q)*x+np.sqrt(.002)*field(r,batch)
            Y.append(evaluate(x,y,fn))
        Y=np.vstack(Y)
        assert Y.shape==(rows,20) and np.isfinite(Y).all()
        assert abs(Y[:,18]).max()<1.e-9
        hi=Y[:,:14].copy()
        hi[:,12]*=-1
        hi=np.ceil((hi+1.e-9)*2**28).astype(np.int64)
        assert abs(Y).max()<1.e5 and abs(hi).max()<2**46
        dest=out.with_suffix('.tmp.npz')
        np.savez_compressed(dest,part=j,upper=hi.sum(0),sha=hashlib.sha256(Y.tobytes()).hexdigest(),avg=Y.mean(0),maxima=abs(Y).max(0))
        dest.replace(out)
        return j
    try:
        with ThreadPoolExecutor(n) as pool:
            for j in pool.map(work,range(nb)):
                if j%16==15:print(j+1,round(time.monotonic()-begin,2),flush=True)
    finally:
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(fn.library._handle)
        tmp.cleanup()
if __name__=='__main__':run(int(sys.argv[1]))
