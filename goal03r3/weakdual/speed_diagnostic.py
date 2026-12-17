"""Diagnostic for a bit-exact Horner substitution. No formal samples."""
from fixed import *
import inspect
def fast_grid():
    compiler=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cmd=[str(compiler),'cc'] if compiler.is_file() else [os.environ.get('CC','cc')]
    tmp=tempfile.TemporaryDirectory(prefix='tirg_horner_',ignore_cleanup_errors=True)
    path=Path(tmp.name)/('grid.dll' if os.name=='nt' else 'grid.so')
    subprocess.run([*cmd,'-std=c++17','-fno-exceptions','-fno-rtti','-O3','-mavx2','-ffp-contract=off','-fno-fast-math','-fPIC','-shared',str(here/'horner.cpp'),'-o',str(path)],check=True)
    lib=ct.CDLL(str(path))
    fn=lib.horner
    fn.argtypes=3*[ct.c_int]+3*[ct.c_void_p]
    fn.restype=None
    def peak(c,z):
        p=np.ascontiguousarray(c)
        x=np.ascontiguousarray(z)
        n,m=len(c),z.shape[1]
        assert p.shape==(n,2,3,35) and p.dtype==x.dtype==np.float64 and len(x) in [1,n]
        y=np.empty((n,2,m),np.float64)
        fn(n,m,m if len(x)>1 else 0,p.ctypes.data,x.ctypes.data,y.ctypes.data)
        return y
    source=inspect.getsource(evalgrid)
    source=source[:source.index('        power=')]+'        num=peak(c,z)'+source[source.index('**2*W'):]
    scope=dict(evalgrid.__globals__,peak=peak)
    exec(source,scope)
    out=scope['evalgrid']
    out.dll=lib
    return tmp,out
def tune(which):
    source=(here/'lanes.cpp').read_text()
    if 'inline' in which:
        for token in (' C operator',' C& operator',' void shift',' P& operator',' P operator',' P<n+m> operator',' P<(n>m?n:m)> operator',' auto operator'):
            source=source.replace(token,' __attribute__((always_inline))'+token)
    if 'alias' in which:
        source=source.replace('V *values,V *meta,Space<d>*w','V *__restrict__ values,V *__restrict__ meta,Space<d>* __restrict__ w')
    assert set(which)<={'inline','alias'}
    with tempfile.TemporaryDirectory() as src:
        p=Path(src)/'lanes.cpp'
        p.write_text(source,encoding='utf-8')
        local=inspect.getsource(prepare)
        local=local.replace('source=here/', 'source=Path(src)/')
        scope=dict(prepare.__globals__,src=src)
        exec(local,scope)
        return scope['prepare'](simd=True)

def diagnostic(which=()):
    tmp,fast=fast_grid()
    tmp2,fn=prepare(simd=True)
    tmp3,fn1=tune(which)
    rng=np.random.default_rng(1856257)
    for n in [128]*3:
        data=inputs(rng,n)
        tic=time.process_time()
        args=(*fn(*data),norm(data[0]))
        a=time.process_time()
        args1=(*fn1(*data),norm(data[0]))
        b=time.process_time()
        x=evalgrid(*args)
        c=time.process_time()
        y=fast(*args1)
        d=time.process_time()
        assert all(v.tobytes()==w.tobytes() for v,w in zip(args,args1))
        assert x.tobytes()==y.tobytes()
        print('CPU s, old/new line, old/new grid',a-tic,b-a,c-b,d-c,'bitwise match',x.shape,flush=True)
    close(tmp,fast)
    close(tmp2,fn)
    close(tmp3,fn1)
if __name__=='__main__':diagnostic(sys.argv[1:])
