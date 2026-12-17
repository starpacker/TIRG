"""CPU evaluation of the static prior at the shifted starting center."""
from start import *
import ctypes as ct,subprocess,tempfile
here=Path(__file__).resolve().parent
def prepare():
    compiler=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cmd=[str(compiler),'cc'] if compiler.is_file() else [os.environ.get('CC','cc')]
    tmp=tempfile.TemporaryDirectory(prefix='tirg_ashen_',ignore_cleanup_errors=True)
    path=Path(tmp.name)/('eval.dll' if os.name=='nt' else 'eval.so')
    subprocess.run([*cmd,'-O3','-ffp-contract=off','-fno-fast-math','-fPIC','-shared',str(here/'point.c'),'-o',str(path)],check=True)
    lib=ct.CDLL(str(path))
    fn=lib.eval
    I,P=ct.c_int,ct.c_void_p
    fn.argtypes=[I,P,P,I,P,P,I,P,P,P]
    fn.restype=None
    i,j,k,C,L,z,D,Q=weak.tables()
    c,l,z,d=C[:,15],L[15],z[15],D[:,15]
    der0=i==61;der1=j==61;der2=k==61
    der=np.bincount(j[der0],weights=c[der0],minlength=123)+np.bincount(i[der1],weights=c[der1],minlength=123)+np.bincount(i[der2],weights=c[der2],minlength=123)
    c0=float(c[der0 & der1 & der2][0])
    table=np.ascontiguousarray(np.r_[d,1/Q,der,l],dtype=np.float64)
    tri=np.ascontiguousarray(np.column_stack([i,j,k]),dtype=np.int32)
    pairs=np.ascontiguousarray(force.tables[1][:,:3],dtype=np.int32)
    ids=np.searchsorted(force.ids,force.code(force.wave)).astype(np.int32)
    assert np.array_equal(force.ids[ids],force.code(force.wave))
    c=np.ascontiguousarray(c,dtype=np.float64)
    def evaluate(x):
        assert x.shape[1]==123 and x.dtype==np.complex128 and len(x)%8==0
        xx=np.ascontiguousarray(np.ascontiguousarray(x).view(float).reshape(-1,8,123,2).transpose(0,2,3,1))
        out=np.empty((len(x)//8,7,8),dtype=np.float64)
        fn(len(x)//8,xx.ctypes.data,pairs.ctypes.data,len(pairs),tri.ctypes.data,c.ctypes.data,len(c),ids.ctypes.data,table.ctypes.data,out.ctypes.data)
        U,R,X,G,phi,phi2,p=out.transpose(1,0,2).reshape(7,-1)
        return np.exp(.5*R-U),R,X,G,phi,phi2,p,c0,z,d[61]
    return (lib,tmp),evaluate
if __name__=='__main__':
    m,f=prepare();tmp,a=force.prepare()
    rng=np.random.default_rng(924511)
    u=field(rng,256)
    print('prior ingredients errors',*[np.max(abs(x-y)) for x,y in zip(data(u,a),f(u))])
    tic=time.perf_counter()
    for _ in range(256):f(field(rng,256))
    print('seconds',time.perf_counter()-tic)
