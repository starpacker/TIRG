"""Host system for the two shifted trigonometric cubatures."""
from pathlib import Path
import numpy as np,ctypes as ct,os,tempfile,subprocess,time
import itertools,sys,threading
here=Path(__file__).resolve().parent
wave=np.asarray([u for u in itertools.product(range(-3,4),repeat=3) if sum(i*i for i in u)<=9])
n=len(wave)
assert n==123
Q=1+9*(wave**2).sum(1)
leg=np.asarray([[1,0,0],[1,1,0],[1,2,0],[2,1,0]])
def axis(y):
    return np.stack([np.sqrt(2)*getattr(np,'cos' if i>0 else 'sin')(2*np.pi*abs(i)*y)
                     if i else 1+0*y for i in range(-3,4)],axis=-1)
def trig(k,u):
    if any(abs(k)!=abs(u)):return 0.
    w=complex(1)
    for a,b in zip(k,u):
        if b:w*=(-1j*np.sign(a) if b<0 else 1.)/np.sqrt(2)
    return w
te=np.array([[trig(k,u) for u in wave] for k in leg])
proj=np.stack((np.sqrt(2)*te.real,np.sqrt(2)*te.imag),axis=1).reshape(8,123)
assert np.max(abs(proj@proj.T-np.eye(8)))<1.e-14
grid=axis((np.arange(9)[None,:]+np.arange(2)[:,None]*.5)/9)
idx=((wave+3)@np.array([49,7,1])).astype(np.int32)
plan=b''.join(t.tobytes() for t in [grid,Q.astype(float),proj,idx])
def aligned(n):
    a=np.empty(n+4,dtype=np.float64)
    i=(-a.ctypes.data//8)%4
    return a[i:i+n]
def prepare():
    cc=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    compiler=[str(cc),'cc'] if cc.exists() else [os.environ.get('CC','cc')]
    td=tempfile.TemporaryDirectory(prefix='tirg_pressure_',ignore_cleanup_errors=True)
    path=Path(td.name)/('field.dll' if os.name=='nt' else 'field.so')
    subprocess.run([*compiler,'-O3','-march=native','-fno-fast-math','-ffp-contract=off','-fPIC','-shared',
                    str(here/'field.c'),'-o',str(path),'-lm'],check=True)
    lib=ct.CDLL(str(path));fn=lib.scan
    fn.argtypes=[ct.c_int]+[ct.c_void_p]*5
    fn.restype=None
    data=ct.create_string_buffer(plan)
    tls=threading.local()
    def call(x):
        n=len(x)
        assert x.shape==(n,123) and n%4==0
        a=aligned(n*123)
        a[:]=x.reshape(n//4,4,123).transpose(0,2,1).ravel()
        out=aligned(n*20)
        if not hasattr(tls,'work'):
            tls.work=aligned(4*1458*10)
            tls.extra=aligned(4*1458)
        fn(n//4,ct.addressof(data),a.ctypes.data,out.ctypes.data,tls.work.ctypes.data,tls.extra.ctypes.data)
        return out.reshape(n//4,20,4).transpose(0,2,1).reshape(n,20)
    def clean():
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(lib._handle)
        td.cleanup()
    return call,clean
def design(n=512):
    return np.random.default_rng(292331).standard_normal((n,123))/np.sqrt(Q+.6)
if __name__=='__main__':
    fn,clean=prepare()
    try:
        x=design()
        t=time.perf_counter()
        out=fn(x)
        print('wall us',1.e6*(time.perf_counter()-t)/len(x))
        print('mean min max first')
        for row in np.stack((out.mean(0),out.min(0),out.max(0),out[0]),1):print(*row)
    finally:clean()
