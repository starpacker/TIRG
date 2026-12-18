"""Unit directions only, indexed by block. Rebuild histograms without trajectories."""
import os
for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
from hashlib import sha256
import numpy as np
import ctypes as ct,subprocess,tempfile,time,sys
from concurrent.futures import ThreadPoolExecutor
from itertools import product
here=Path(__file__).resolve().parent
def build():
    compiler=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    com=[str(compiler),'cc'] if compiler.is_file() else [os.environ.get('CC','cc')]
    holder=tempfile.TemporaryDirectory(prefix='tirg_sphere_',ignore_cleanup_errors=True)
    path=Path(holder.name)/('lines.dll' if os.name=='nt' else 'lines.so')
    subprocess.run([*com,'-O3','-ffp-contract=off','-fno-fast-math','-fPIC','-shared',str(here/'lines.c'),'-o',str(path)],check=True)
    lib=ct.CDLL(str(path));fn=lib.lines
    I,P=ct.c_int,ct.c_void_p
    fn.argtypes=[I,I,I,P,P,P,P,P];fn.restype=None
    return (lib,holder),fn
def structure():
    X=np.array([x for x in product(range(-3,4),repeat=3) if np.dot(x,x)<=9])
    K=9*(X*X).sum(-1)
    assert len(K)==123 and K[61]==0
    lookup={tuple(v):i for i,v in enumerate(X)}
    t=[];coef=[]
    extra=sorted({tuple(x+y) for x in X for y in X if tuple(x+y)<(0,0,0)}-set(lookup))
    Y=np.vstack((X[:61],extra))
    assert len(Y)<500
    for i in range(len(Y)):
        for j in range(123):
            k=lookup.get(tuple(Y[i]-X[j]),-1)
            if k<j or j==61 or k==61:continue
            q=-9*int(X[j]@X[k])
            if not q:continue
            t.append((i,j,k))
            coef.append(q*(1 if j==k else 2)/np.sqrt((K[j]+2.)*(K[k]+2.)))
    print('Fourier real coefficients',len(K),'triples',len(t),flush=True)
    return (np.array(t,dtype=np.int32),np.array(coef),K/(K+2.))
def evaluate(fn,pack,x):
    n=len(x)
    x=np.ascontiguousarray(x,dtype=np.float64)
    assert x.shape==(n,123)
    z=np.empty((n,4))
    fn(n,len(pack[0]),int(pack[0][-1,0])+1,*[v.ctypes.data for v in (*pack,x,z)])
    assert np.all(np.isfinite(z)) and np.min(z)>=0
    return z
def pilot():
    from cone_pilot import make,row
    owner,fn=build()
    P,K,ii,m=make()
    pack=structure()
    x=np.random.default_rng(875542).normal(size=(150,123))
    got=evaluate(fn,pack,x)[:,:3]
    want=row(x,ii,m,K)[:,:3]
    print('pilot matrix max errors',np.max(np.abs(got-want),axis=0),flush=True)
    assert np.max(abs(got-want))<2e-13
    def one(j):
        rng=np.random.default_rng(223190+j)
        x=rng.normal(size=(16384,123))
        return evaluate(fn,pack,x)
    start=time.perf_counter();cpu=time.process_time()
    with ThreadPoolExecutor(6) as pool:z=np.vstack(list(pool.map(one,range(64))))
    print('seconds',time.perf_counter()-start,'CPU',time.process_time()-cpu,'mean',z.mean(0),'maximum',z.max(0))
    print('top H rows',z[np.argsort(-z[:,1])[:6]])


seed=57012474025628027503854883370
block=1<<17
nblock=256
base=10000
maxi=50000
# sin angular radius in multiples of .001.
radii=(0,5,10,15,20,25,30,35,40,45,50,55,60,65,70,80,90,100,110,120,140,160,180,210,250)
def ranks(i):
    if i:return tuple(1<<j for j in range(20))
    return tuple(sorted({max(1,((8+k)<<j)//8) for j in range(24) for k in range(8)}|{1<<24}))
def hist(z):
    a,h,l,g=z.T
    assert np.min(z)>=0 and np.max(a)<.976 and np.max(h)<3.087
    mu2=.976**2+3.267*g
    out=[]
    for i,num in enumerate(radii):
        if i==0:ar=np.sqrt(h*h+a*a)
        else:
            t=num/1000
            ar=np.sqrt(.976**2+(np.sqrt(h*h+4*t*l+4*t*t*mu2)+3.087*t*t)**2)
        val=np.ceil((ar+2e-7)*base).astype(np.int64)
        assert val.min()>0 and val.max()<maxi
        out.append(np.bincount(val,minlength=maxi))
    return np.asarray(out,dtype=np.int32)
def work(fn,pack,j):
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,j])))
    raw=np.empty((block,4))
    for i in range(0,block,8192):
        raw[i:i+8192]=evaluate(fn,pack,rng.standard_normal((8192,123)))
    h=hist(raw)
    return j,h,sha256(h.tobytes()).hexdigest(),raw.max(0),raw.mean(0)
def formal():
    tic=time.perf_counter();cpu=time.process_time()
    owner,fn=build()
    pack=structure()
    histos=np.zeros((len(radii),maxi),dtype=np.int64)
    hashes=[];mx=[];means=[]
    print('start',time.strftime('%Y-%m-%d %H:%M:%S'),'blocks',nblock,'block',block,flush=True)
    with ThreadPoolExecutor(6) as pool:
        for j,h,d,m,u in pool.map(lambda j:work(fn,pack,j),range(nblock)):
            assert len(hashes)==j and np.all(h.sum(1)==block)
            histos+=h
            hashes.append(d);mx.append(m);means.append(u)
            if (j+1)%16==0:print('progress',j+1,'sec',time.perf_counter()-tic,'cpu',time.process_time()-cpu,'maxima',np.max(mx,axis=0),flush=True)
    assert len(set(hashes))==nblock
    np.savez_compressed(here/'sphere.npz',histograms=histos,hashes=hashes,means=means,mx=mx,seed=str(seed),block=block,nblock=nblock,radii=radii)
    print('finish',time.strftime('%Y-%m-%d %H:%M:%S'),'wall',time.perf_counter()-tic,'cpu',time.process_time()-cpu,'sha',sha256(histos.tobytes()).hexdigest())
if __name__=='__main__':
    assert __debug__
    if sys.argv[1:]==['formal']:formal()
    else:pilot()
