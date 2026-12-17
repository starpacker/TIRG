"""Fresh static Gibbs quadrature for clock and angular constraints."""
import os,sys
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[key]='1'
import numpy as np
from pathlib import Path
import hashlib,time,subprocess,ctypes as ct,tempfile
from multiprocessing import get_context
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'bridge'))
import force
folder=Path(tempfile.gettempdir())/'tirg_gibbs_clock_new_v1'
seed=73861531865131907804922639
n=16384
levels=[128,512]
def prepare():
    global lib,tmp,fn,K,links
    cc=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    tmp=tempfile.TemporaryDirectory(prefix='tirg_gibbs_',ignore_cleanup_errors=True)
    path=Path(tmp.name)/('field.dll' if os.name=='nt' else 'field.so')
    cmd=[str(cc),'cc'] if cc.is_file() else [os.environ.get('CC','cc')]
    subprocess.run([*cmd,'-O3','-ffp-contract=off','-fno-fast-math','-fPIC','-shared',str(here/'field.c'),'-o',str(path)],check=True)
    lib=ct.CDLL(str(path))
    I,P=ct.c_int,ct.c_void_p
    fn=lib.sums
    fn.argtypes=[I,P,P,I,P,P];fn.restype=None
    i,j,m=force.i,force.j,force.m
    assert len(force.ids)==829 and np.array_equal(force.idx,-force.idx[::-1])
    assert np.all(force.idx[m]==force.wave[i]+force.wave[j])
    links=np.ascontiguousarray(np.column_stack([i,j,m,-9*(force.wave[i]*force.wave[j]).sum(1)]),np.int32)
    K=np.ascontiguousarray(np.r_[force.K,9*(force.idx**2).sum(1)],np.int32)
    assert np.count_nonzero(K[123:]<=81)==123
def batch(rng,h):
    z=rng.standard_normal((h,123))
    w=z[:,:61]+1j*z[:,62:]
    x=np.column_stack([w,z[:,61]*np.sqrt(2.),w[:,::-1].conj()])/np.sqrt(2*(force.K+1.6))
    packed=np.ascontiguousarray(x.view(float).reshape(-1,8,123,2).transpose(0,2,3,1))
    raw=np.zeros((h//8,5,8))
    fn(h//8,packed.ctypes.data,links.ctypes.data,len(links),K.ctypes.data,raw.ctypes.data)
    return x,raw.transpose(1,0,2).reshape(5,h)
def test():
    prepare()
    x,t=batch(np.random.default_rng(93917317),256)
    from scipy.fft import fftn,ifftn
    w=force.wave.T
    a=np.zeros((len(x),13,13,13),complex)
    a[(slice(None),*w)]=x
    def space(v):return ifftn(v,axes=(1,2,3),norm='forward').real
    def avg(v):return v.mean((1,2,3))
    r=space(a)
    f=0
    for k in w:
        v=a.copy()
        v[(slice(None),*w)]*=3j*k
        f+=space(v)**2
    b=fftn(f,axes=(1,2,3),norm='forward')[(slice(None),*w)]
    res=np.stack([avg(r*r),avg(f+r*r),avg(r**4),avg(f*f),(abs(b)**2).sum(1)])
    print('max discrepancy / (1+value)',(abs(res-t)/(1+t)).max(1))
    assert np.allclose(res,t,rtol=1e-11,atol=1e-11)
def frozen():
    for line in (here/'freeze.sha256').read_text().splitlines():
        sig,name=line.split()
        assert hashlib.sha256((here/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==sig,name
def part(j):
    p=folder/f'part_{j:03}.npz'
    if p.exists():
        with np.load(p) as f:assert f['j']==j
        return
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,j])))
    now=time.perf_counter()
    chunks=[];count=0;gap=1.;total=0;check=hashlib.sha256()
    while count<n:
        x,t=batch(rng,1024)
        B,R,V,W,D=t
        Z=rng.random(len(B))
        d=V/24-.3*B+.54
        assert (d>=0).all() and np.isfinite(t).all() and np.all((W>=D)&(D>=0))
        diff=np.exp(-d)-Z
        gap=min(gap,abs(diff).min())
        assert gap>1e-12
        ix=np.flatnonzero(diff>0)[:n-count]
        check.update(np.asarray(ix+total,dtype='<i8').tobytes())
        chunks.append(t[:,ix])
        count+=len(ix)
        total+=len(B)
    B,R,V,W,D=np.concatenate(chunks,axis=1)
    T=np.sqrt(D)/R
    a=np.ceil(1e10*T+100).astype(np.int64)
    b=np.ceil(1e10*.0000064*D+100).astype(np.int64)
    c=np.ceil(1e10*.0000064*W+100).astype(np.int64)
    check.update(np.array([a,b,c],dtype='<i8').tobytes())
    def hist(x,step,minimum,maximum):
        i=np.arange(minimum,maximum+1,dtype=np.int64)*step
        return n-np.searchsorted(np.sort(x),i,side='right')
    data=dict(j=j,total=total,sha=check.hexdigest(),gap=gap,
        T=hist(a,10**7,1000,1800),D=hist(b,10**6,1200,4000),W=hist(c,10**6,1200,4000),
        upper_mean=int(b.sum()),maxima=[a.max(),b.max(),c.max()])
    temp=p.with_suffix('.tmp.npz')
    np.savez_compressed(temp,**data);temp.replace(p)
    print(j,round(time.perf_counter()-now,3),gap,time.strftime('%H:%M:%S'),flush=True)
def merge(m):
    fields={}
    for j in range(m):
        with np.load(folder/f'part_{j:03}.npz') as f:
            assert f['j']==j
            for k in f.files:fields.setdefault(k,[]).append(f[k])
    p=here/f'fields_{m}.npz'
    if p.exists():
        with np.load(p) as f:assert all(np.array_equal(f[k],v) for k,v in fields.items())
    else:
        a=p.with_suffix('.tmp.npz')
        np.savez_compressed(a,**fields);a.replace(p)
    print('merged',m,flush=True)
if __name__=='__main__':
    if sys.argv[1:]==['test']:test()
    elif sys.argv[1]=='formal':
        frozen()
        folder.mkdir(exist_ok=True)
        with get_context('spawn').Pool(int(sys.argv[2]),initializer=prepare) as workers:
            for m,l in zip(levels,[0]+levels):
                list(workers.imap_unordered(part,range(l,m)))
                merge(m)
    else:raise ValueError(sys.argv[1:])
