"""Static block of exchangeable inflated Gaussian integrals for the rejected atom."""
from diagnostic import here,ether,st,np,K,real,fourier,direct,basis,white,rel_entr,os,sys,time,Path
import subprocess,tempfile,ctypes as ct
wave=st.wave
def prepare():
    cc=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    compiler=[str(cc),'cc'] if cc.exists() else [os.environ.get('CC','cc')]
    stage=tempfile.TemporaryDirectory(prefix='tirg_invisible_',ignore_cleanup_errors=True)
    path=Path(stage.name)/('kernel.dll' if os.name=='nt' else 'kernel.so')
    subprocess.run([*compiler,'-O3','-fno-fast-math','-ffp-contract=off','-fPIC','-shared',
                    str(here/'score.c'),'-o',str(path),'-lm'],check=True)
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
    many=lib.bundle
    many.argtypes=I,I,P,P,P,P,I,P,P,P,P
    many.restype=None
    k,t,i,d,l=[z.ctypes.data for z in arrays]
    args=(k,t,len(table),i,d,l)
    def call(x):
        assert x.shape[1]==123 and len(x)%8==0 and arrays
        a=np.ascontiguousarray(x.reshape(-1,8,123).view(float).reshape(-1,8,123,2).transpose(0,2,3,1))
        out=np.empty((len(x),3,123))
        fn(len(x)//8,a.ctypes.data,*args,out.ctypes.data)
        return out
    def bundle(x,g):
        assert g.shape[0]==len(x) and g.shape[2]==123 and len(x)%8==0 and arrays
        m=g.shape[1]
        a=np.ascontiguousarray(x.reshape(-1,8,123).view(float).reshape(-1,8,123,2).transpose(0,2,3,1))
        b=np.ascontiguousarray(g.view(float).reshape(-1,8,m,123,2).transpose(0,2,3,4,1))
        out=np.empty((len(x)//8,m,8,3))
        many(len(x)//8,m,a.ctypes.data,b.ctypes.data,*args,out.ctypes.data)
        return out.transpose(0,2,1,3).reshape(-1,m,3)
    def cleanup():
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(lib._handle)
        stage.cleanup()
    return cleanup,call,bundle

def sample(rng,fn,n,verify=False):
    _,call,bundle=fn
    x=fourier(rng.standard_normal((n,123)))/np.sqrt(K+1.6)
    a=call(x)
    b,amin=basis(a)
    sc,m,C=1.001,8,48.
    u,z,l=white(rng,n,b,m)
    lr=(3+120*m)*np.log(sc)+(1-sc*sc)*(l+np.sum(z*z,axis=(1,2)))/2
    g=fourier(sc*(u+np.concatenate((z,-z),1)))
    out=bundle(x,g)
    if verify:
        y=direct(x)
        assert np.max(abs(a-y))<1e-10
        assert np.max(abs(real(g)@b.transpose(0,2,1)-(sc*u)@b.transpose(0,2,1)))<1e-12
        true=np.stack([ether.checkdirect(x,g[:,j]/np.where(K==0,1.1,1.0001))[:,[0,4,5]] for j in range(2*m)],1)
        print('basis and independent FFT error',np.max(abs(a-y)),np.max(abs(true-out),axis=(0,1)),flush=True)
        assert np.max(abs(true-out))<1e-9
    w=np.exp(out[:,0,0])
    A,B=out[:,:,1],out[:,:,2]
    r=-np.expm1(np.minimum(0,A))
    q=1-np.clip(np.exp(-.0025*np.logaddexp(0,-B/.0025)),.1,.999935)
    v=np.clip(ether.trials(x)[0].mean(1),0,9)
    gap=np.mean(rel_entr(r,q),axis=1)-rel_entr(r.mean(1),q.mean(1))
    assert np.min(gap)>-1e-12
    z=np.minimum(np.maximum(0,gap),v/(2*C))
    score=16*w*np.exp(lr)*z*(v-C*z)
    return score,gap,amin

def pilot():
    rng=np.random.default_rng(69412555)
    fn=prepare()
    try:
        sample(rng,fn,32,True)
        tic=time.time()
        rows=[sample(rng,fn,128) for _ in range(40)]
        a=np.concatenate([r[0] for r in rows])
        t=(time.time()-tic)/len(a)
        print('min basis norm, average, sd, max, microsec, projected minutes',
              min(r[2] for r in rows),a.mean(),a.std(),a.max(),t*1.e6,t*2**17/60)
        for k in [2,3,4,5,6]:
            print('lambda, static lower forecast',k,(np.log1p(k*a).mean()-11/2**17)/(k*.636055))
    finally:fn[0]()
if __name__=='__main__':pilot()
