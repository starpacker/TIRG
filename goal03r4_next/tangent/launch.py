"""Two one-sided product tests for the initial affine lift. Run check before formal."""
from prep import *
import subprocess,tempfile,ctypes as ct,time,os,hashlib,json
from concurrent.futures import ThreadPoolExecutor
here=Path(__file__).resolve().parent
seed=59246383175520947455929307918348241
count=512
caps=np.array([6.,.25])
def prepare():
    cc=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    compiler=[str(cc),'cc'] if cc.exists() else [os.environ.get('CC','cc')]
    td=tempfile.TemporaryDirectory(prefix='tirg_steady_lift_',ignore_cleanup_errors=True)
    path=Path(td.name)/('kernel.dll' if os.name=='nt' else 'kernel.so')
    subprocess.run([*compiler,'-O3','-fno-fast-math','-ffp-contract=off','-fPIC','-shared',str(here/'affine.c'),'-o',str(path),'-lm'],check=True)
    lib=ct.CDLL(str(path));fn=lib.price
    P,I=ct.c_void_p,ct.c_int
    fn.argtypes=I,P,P,P,P,P,P,I,P,P,P
    fn.restype=None
    wave=st.wave
    i,j=np.triu_indices(123)
    def code(w):return (w+6)@np.array([169,13,1])
    pairs=code(wave[i]+wave[j])
    codes=code(wave)
    keep=(i!=61)&(j!=61)&(pairs<=codes[61])
    val,npair=np.unique(pairs[keep],return_inverse=True)
    assert len(val)==415
    ix=np.argsort(npair,kind='stable')
    table=np.column_stack((i[keep],j[keep]))[ix]
    offset=np.r_[0,np.cumsum(np.bincount(npair))]
    idx=np.full(415,-1)
    idx[np.searchsorted(val,codes[:61])]=np.arange(61)
    triples=np.stack((j1,j2,j3),axis=1)
    mask=(triples!=61).all(axis=1)
    # Group conjugate pairs to reduce the cubic sum.
    other=122-triples[:,::-1]
    def pack(x):return x@np.array([123**2,123,1])
    assert not np.any(mask&(pack(triples)==pack(other)))
    sel=mask&(pack(triples)<pack(other))
    y=triples[sel]
    i=np.searchsorted(pack(triples),pack(other[sel]))
    assert (triples[i]==other[sel]).all()
    co=C[sel,15]+C[i,15]
    pair=C[(j2==61)&(j1<61),15]
    vec=np.r_[D[:61,15]+D[:61:-1,15],pair]
    assert len(vec)==122
    cs=np.r_[C[(j1==61)&(j2==61)&(j3==61),15],L[15],z[15],-sum(D[:,15]/Q),D[61,15]]
    arrays=[np.ascontiguousarray(x,dtype=np.int32) for x in (table,offset,idx,y)]+[np.ascontiguousarray(x,float) for x in (co,vec,cs)]
    args=[a.ctypes.data for a in arrays]
    def call(x):
        n=len(x)
        assert arrays and x.shape==(n,123) and n%8==0
        data=np.ascontiguousarray(x.view(float).reshape(n//8,8,123,2).transpose(0,2,3,1))
        out=np.zeros((n,2))
        fn(n//8,data.ctypes.data,*args[:5],len(y),*args[5:],out.ctypes.data)
        return out
    def clean():
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(lib._handle)
        td.cleanup()
    return call,clean
def oracle(x):
    y=x.copy()
    t=y[:,61].real.copy()
    y[:,61]=0
    r=dot(y,y)
    c=np.mean(st.space(y)**3,1)/6
    e=lensweak.density(x)[:,0,15]
    q=1+.5*r
    l=L[15]+(abs(y[:,:61])**2)@C[(j2==61)&(j1<61),15]
    u=(y[:,j1]*y[:,j2]*y[:,j3]).real@C[:,15]
    v=((.5-z[15]/4)*l*l+D[61,15])/q
    b=(l*u-c*v)/q+t*v
    a=e-(q*t+c+t**3/6)*b+v
    W=np.exp(.3*dot(x,x)-np.mean(st.space(x)**4,axis=1)/24)
    return np.stack((W*a*a,W*b*b),axis=1)
def check(fn):
    rng=np.random.default_rng(623101)
    for gain in [.3,1,1.6,2.]:
        x=fourier(rng.standard_normal((1024,123)))*gain/np.sqrt(K+1.6)
        y=fn(x)
        e=oracle(x)
        print('gain max difference',gain,np.max(abs(y-e),0),flush=True)
        assert np.max(abs(y-e))<1.e-11
    t=time.perf_counter()
    for _ in range(16):fn(x)
    print('us',1.e6*(time.perf_counter()-t)/len(x)/16)
def block(fn,j):
    tic=time.thread_time()
    rng=np.random.default_rng(np.random.SeedSequence([seed,j]))
    u=[]
    for _ in range(32):
        x=fourier(rng.standard_normal((2048,123)))/np.sqrt(K+1.6)
        u.append(fn(x))
    x=np.vstack(u)
    assert np.isfinite(x).all() and x.min()>=0
    y=np.floor((np.log1p(-(.999/caps)*np.minimum(x+1.e-9,caps))-1.e-14)*2**44).astype('<i8')
    assert np.max(abs(y))*float(len(y))<9.e18
    return dict(j=j,total=y.sum(0).tolist(),mean=x.mean(0).tolist(),peak=x.max(0).tolist(),sha=hashlib.sha256(y.tobytes()).hexdigest(),cpu=time.thread_time()-tic)
def main(mode,threads=4):
    assert __debug__ and mode in ('check','formal','cold')
    fn,clean=prepare()
    try:
        if mode=='check':return check(fn)
        target=here/'affine.jsonl'
        old=[json.loads(row) for row in target.read_text().splitlines()] if target.exists() else []
        start=len(old) if mode=='formal' else 0
        if mode=='cold':assert len(old)==count
        t=time.perf_counter()
        with ThreadPoolExecutor(threads) as pool:
            jobs=[pool.submit(block,fn,j) for j in range(start,count)]
            for j,task in enumerate(jobs,start):
                rec=task.result()
                if mode=='formal':
                    with target.open('ab') as stream:stream.write((json.dumps(rec,separators=(',',':'))+'\n').encode())
                else:
                    assert all(rec[a]==old[j][a] for a in ['sha','j','total'])
                if j%8==0 or j==count-1:print(mode,j,rec['total'],rec['sha'][:18],round(time.perf_counter()-t,3),flush=True)
    finally:clean()
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 4)
