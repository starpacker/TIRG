"""Static zero-coordinate bounds. Independent linear Gaussian pairs."""
from pathlib import Path
import sys,hashlib
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'orbit'))
from kernel import pair,np,st,K
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
import tempfile,subprocess,os,time

def build():
    folder=Path(tempfile.gettempdir())
    cc=folder/'tirg22zig/ziglang/zig.exe'
    cmd=[str(cc),'cc'] if cc.exists() else [os.environ.get('CC','cc')]
    stage=tempfile.TemporaryDirectory(prefix='tirg_zero_')
    p=Path(stage.name)/('zero.dll' if os.name=='nt' else 'zero.so')
    subprocess.run([*cmd,'-O3','-fno-fast-math','-ffp-contract=off','-fPIC','-shared',
                    str(home/'zero.c'),'-o',str(p),'-lm'],check=True)
    lib=ct.CDLL(str(p))
    fn=lib.project
    P,I=ct.c_void_p,ct.c_int
    fn.argtypes=I,P,P,P,P,I,P,P,P,P
    fn.restype=None
    wave=st.wave
    def code(w):
        return (w+6)@np.array([169,13,1])
    i,j=np.triu_indices(123)
    ids,m=np.unique(code(wave[i]+wave[j]),return_inverse=True)
    assert len(ids)<=925
    c=code(wave)
    f=np.searchsorted(c,ids[m])
    f=np.where(c[np.minimum(f,122)]==ids[m],f,-1)
    tb=np.column_stack([i,j,m,f,K[i]+K[j]-K[f]])
    dd=np.searchsorted(ids,code(2*wave))
    ll=np.searchsorted(ids,code(wave[:,None]-wave[None,:]))
    arrays=[np.ascontiguousarray(a,np.int32) for a in (K,tb,np.searchsorted(ids,c),dd,ll)]
    def call(x,y):
        assert x.shape==y.shape and x.shape[1]==123 and len(x)%8==0
        def pack(x):
            return np.ascontiguousarray(x.reshape(-1,8,123).view(float).reshape(-1,8,123,2).transpose(0,2,3,1))
        a,b=pack(x),pack(y)
        out=np.empty((len(x),9))
        k,t,i,d,l=[z.ctypes.data for z in arrays]
        fn(len(x)//8,a.ctypes.data,b.ctypes.data,k,t,len(tb),i,d,l,out.ctypes.data)
        return out
    def cleanup():
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(lib._handle)
        stage.cleanup()
    return cleanup,call

def columns(a):
    lw,u,lp,var,x2,x,g,A,dA=a.T
    r=-np.expm1(np.minimum(0,A))
    psi=np.where(A<1e-8,-(1-r)*dA,0.)
    w=np.exp(lw)
    a=2.45
    d=x-.0005*g
    base=g-a*d-r*g
    value=np.maximum((base+(2+.002*a)*psi)**2,np.where(A>-1e-8,base**2,0.))
    keep=(24*u<=5.5**4+1e-6)&(x2<=.85**2+1e-7)
    capped=np.exp(lw+np.minimum(lp,8*np.sqrt(var)+var/2))*keep
    first=np.exp(lw+var)*value*keep
    return np.column_stack((first,capped*(r*g)**2,capped*psi**2)),w

def run(workers):
    for row in (home/'freeze.sha256').read_text('ascii').splitlines():
        sha,f=row.split()
        assert hashlib.sha256((home/f).read_bytes()).hexdigest()==sha
    seed=int((home/'seed.txt').read_text('ascii').strip(),16)
    cleanup,call=build()
    def block(j):
        rng=np.random.default_rng(np.random.SeedSequence(seed,spawn_key=(j,)))
        a=np.vstack([call(*pair(rng,256)) for k in range(16)])
        assert np.isfinite(a).all()
        c,w=columns(a)
        y=np.log1p((w[:,None,None]*np.array([0.,1.])-c[:,:,None])/np.array([700.,350.,350.])[None,:,None])
        assert abs(y).max()<.25 and np.isfinite(y).all()
        lo=np.floor((y-1.001e-10)*2**48).astype(np.int64).sum(0)
        return lo,np.r_[w.mean(),c.mean(0),c.max(0)]
    start=time.perf_counter()
    out=[]
    try:
        with ThreadPoolExecutor(workers) as pool:
            for j,r in enumerate(pool.map(block,range(512))):
                out.append(r)
                if j%128==127:print(j+1,time.perf_counter()-start,flush=True)
    finally:
        cleanup()
    lo,b=map(np.stack,zip(*out))
    dst=home/'static.npz'
    if dst.exists():
        with np.load(dst) as old:
            assert abs(lo-old['lo']).max()<4096
            np.testing.assert_allclose(b,old['stats'],atol=1.e-8,rtol=1.e-7)
    else:
        np.savez(dst,lo=lo,stats=b)
    print('diagnostics',b.mean(0),b.max(0))
    print('log endpoints',lo.sum(0)/2**48)
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 6)
