"""Extra test of proposal scores perpendicular to the reference drive."""
import hidden
from hidden import ether,st,here,np,wave,K,os,subprocess,tempfile,ct,Path
def prepare():
    cc=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    compiler=[str(cc),'cc'] if cc.exists() else [os.environ.get('CC','cc')]
    stage=tempfile.TemporaryDirectory(prefix='tirg_invisible_',ignore_cleanup_errors=True)
    path=Path(stage.name)/('kernel.dll' if os.name=='nt' else 'kernel.so')
    subprocess.run([*compiler,'-O3','-fno-fast-math','-ffp-contract=off','-fPIC','-shared',
                    str(here/'orthogonal.c'),'-o',str(path),'-lm'],check=True)
    lib=ct.CDLL(str(path))
    fn=lib.single
    P,I=ct.c_void_p,ct.c_int
    fn.argtypes=I,P,P,P,I,P,P,P,P
    fn.restype=None
    def code(w):return (w+6)@np.array([169,13,1])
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
    def call(x):
        assert x.shape[1]==123 and len(x)%8==0
        a=np.ascontiguousarray(x.reshape(-1,8,123).view(float).reshape(-1,8,123,2).transpose(0,2,3,1))
        out=np.empty((len(x),5))
        k,t,i,d,l=[z.ctypes.data for z in arrays]
        fn(len(x)//8,a.ctypes.data,k,t,len(table),i,d,l,out.ctypes.data)
        return out
    def cleanup():
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(lib._handle)
        stage.cleanup()
    return cleanup,call

A=.0006
L=.38
B=.28
X=.13
threshold=.0006
C=48.
tau=32*.95*L*A
gain=.95*L-.5*L*L*1.138**2*(1+A)
def trial(x,fn):
    lw,k,a,c,b=fn(x).T
    i,j,t,Q,M,z,D,q=ether.tables()
    r=(x[:,i]*x[:,j]*x[:,t]).real@Q
    u=r[:,16]+M[0,15]*x[:,61].real
    p=ether.F(r[:,:16]+M*x[:,61,None].real,z)+(abs(x)**2-1/q)@D
    f=np.clip(ether.F(u,z[0,15]),.25,8)
    g=np.clip(ether.F(-u,z[0,15]),.25,8)
    y=np.clip(p[:,15],.25,12)
    v=np.clip(p.mean(1),0,9)
    lo=np.clip(np.log(f)-b,-24,6)
    delta=lo-np.clip(np.log((f+g)/2)-b,-24,6)
    return np.stack([y,v,a,c,k,np.log(y)-lo,delta,np.exp(lw)],axis=1)
def score(rec):
    y,m,a,c,k,ell,delta,w=rec.T
    d=np.minimum(np.abs(c),2)+2*np.maximum(2*a-.008,0)
    J=L*1.138*(X*d+(B-X)*np.maximum(d-threshold,0))+tau*(a+c)-gain*np.minimum(k,A)
    return w[:,None]*np.stack([tau*y*delta,tau*.13*delta*(2*ell+delta),16*m*J,16*C*J**2],axis=1)
def pilot():
    import martingale_pilot as mp
    clean,fn=prepare()
    rng=np.random.default_rng(510823740153)
    try:
        for s in (.5,1.,2.,4.):
            x=hidden.node(rng,128)*s
            raw=mp.raw(x)
            manual=mp.trials(x,raw)
            data=trial(x,fn)
            print('FFT and trial check',s,abs(data-manual).max(0),flush=True)
            assert np.allclose(data,manual,rtol=1e-10,atol=1e-9)
            assert np.allclose(raw[:,4],fn(x)[:,1],rtol=1e-10,atol=1e-9)
    finally:clean()
if __name__=='__main__':pilot()

