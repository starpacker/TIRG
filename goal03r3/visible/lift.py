"""Exact shell indexing for the sparse quadrature integrand."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'orbit'))
import static as st
from static import np,K,wave,h
from pathlib import Path
import tempfile,os,subprocess,ctypes as ct

root=Path(__file__).resolve().parent
def prepare():
    folder=Path(tempfile.gettempdir())
    cc=folder/'tirg22zig/ziglang/zig.exe'
    compiler=[str(cc),'cc'] if cc.exists() else [os.environ.get('CC','cc')]
    stage=tempfile.TemporaryDirectory(prefix='tirg_orbit_')
    path=Path(stage.name)/('kernel.dll' if os.name=='nt' else 'kernel.so')
    subprocess.run([*compiler,'-O3','-fno-fast-math','-ffp-contract=off','-fPIC','-shared',str(root/'lift.c'),'-o',str(path),'-lm'],check=True)
    lib=ct.CDLL(str(path))
    fn=lib.evaluate
    P,I=ct.c_void_p,ct.c_int
    fn.argtypes=I,P,P,P,P,I,P,P,P,P,P
    fn.restype=None
    def code(w):
        return (w+6)@np.array([169,13,1])
    i,j=np.triu_indices(123)
    pair=code(wave[i]+wave[j])
    ids,m=np.unique(pair,return_inverse=True)
    assert len(ids)<=925
    c=code(wave)
    f=np.searchsorted(c,pair)
    f=np.where(c[np.minimum(f,122)]==pair,f,-1)
    table=np.column_stack([i,j,m,f,K[i]+K[j]-K[f]])
    dd=np.searchsorted(ids,code(2*wave))
    ll=np.searchsorted(ids,code(wave[:,None]-wave[None,:]))
    arrays=[np.ascontiguousarray(a,np.int32) for a in (K,table,np.searchsorted(ids,c),dd,ll)]
    def call(x,y,eta):
        assert eta.shape==(len(x),) and eta.dtype==float and eta.flags.c_contiguous
        assert x.shape==y.shape and x.shape[1]==123 and len(x)%8==0
        def pack(x):
            return np.ascontiguousarray(x.reshape(-1,8,123).view(float).reshape(-1,8,123,2).transpose(0,2,3,1))
        a,b=pack(x),pack(y)
        out=np.empty((len(x),8))
        k,t,i,d,l=[z.ctypes.data for z in arrays]
        fn(len(x)//8,a.ctypes.data,b.ctypes.data,k,t,len(tables),i,d,l,eta.ctypes.data,out.ctypes.data)
        return out
    tables=table
    def cleanup():
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(lib._handle)
        stage.cleanup()
    return cleanup,call

def pair(rng,n):
    q=K+1.6
    g=rng.normal(size=(2*n,123))
    z=(g[:,:61]+1j*g[:,62:])/np.sqrt(2)
    u,v=np.column_stack((z,g[:,61],z[:,::-1].conj())).reshape(2,n,123)
    return u/np.sqrt(q),(1-h*q)*u/np.sqrt(q)+np.sqrt(2*h)*v,rng.normal(size=n)

def direct(x,y,eta):
    f,U,G,W,J=st.action(x)
    d=(1.6+K)*x-G
    v=h/2*st.norm(d)
    l=1+1/np.sqrt(np.maximum(v,1.e-100))
    y=y+h*d*(np.sqrt(l)*eta)[:,None]
    t=1+l*v
    p=st.dot(y-(1-h*(K+1.6))*x,d)/2
    lr=.5*np.log(t)+p-v/2-l*p**2/(2*t)
    _,V,A,Z,B=st.action(y)
    w=x.copy()
    w[:,st.hi]=0
    def act(x):
        f=st.space(x)
        return .01*(2*st.spec(f*st.space(x*K))[:,st.ix]-K*st.spec(f*f)[:,st.ix])
    F=act(x)
    g=act(w)
    g[:,st.hi]=0
    def clip(v):
        return v/np.maximum(1,np.sqrt(st.norm(v)/4))[:,None]
    g[:,61]=0
    F-=clip(g)
    F[:,61]=0
    d=(1.6+K)*x-G
    def gate(U,V,G,A):
        return U-V+st.dot(y-x,G+A-st.Q*(x+y))/2+h/4*(st.norm(G)-st.norm(A))
    jp=(K+2.67)*x+clip(J-(K+2.67)*x)
    return np.column_stack([.3*st.norm(x)-U,W-U,h/4*(st.norm(jp-G)+st.norm(F)),
                            h/2*st.dot(jp-G,F),lr,x[:,61].real,
                            gate(U,V,G,A),gate(W,Z,J,B)])

if __name__=='__main__':
    import time
    with_stage,call=prepare()
    rng=np.random.default_rng(874311)
    x,y,eta=pair(rng,128)
    for scale in [1,3]:
        b=call(scale*x,scale*y,eta)
        a=direct(scale*x,scale*y,eta)
        print('FFT max errors',scale,abs(b-a).max(0))
        assert abs(b-a).max()<1e-8
    t=time.perf_counter()
    results=np.vstack([call(*pair(rng,128)) for j in range(63)])
    print('ms/node',(time.perf_counter()-t)*1e3/len(results))
    w=np.exp(results[:,0])
    print('normalization',w.mean(),'mean under Gibbs',w@results/w.sum(),'rms',np.sqrt(w@(results**2)/w.sum()))
    with_stage()
