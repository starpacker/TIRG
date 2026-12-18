"""Static calculation of the conditional relative entropy variation."""
from design import here,orth,st,K,np,hidden,sys,time,sample
from hidden import ether,wave,os,subprocess,tempfile,ct,Path
from functools import lru_cache
def prepare():
    cc=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    compiler=[str(cc),'cc'] if cc.exists() else [os.environ.get('CC','cc')]
    stage=tempfile.TemporaryDirectory(prefix='tirg_invisible_',ignore_cleanup_errors=True)
    path=Path(stage.name)/('kernel.dll' if os.name=='nt' else 'kernel.so')
    subprocess.run([*compiler,'-O3','-fno-fast-math','-ffp-contract=off','-fPIC','-shared',
                    str(here/'single.c'),'-o',str(path),'-lm'],check=True)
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
        out=np.empty((len(x),8))
        k,t,i,d,l=[z.ctypes.data for z in arrays]
        fn(len(x)//8,a.ctypes.data,k,t,len(table),i,d,l,out.ctypes.data)
        return out
    def cleanup():
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(lib._handle)
        stage.cleanup()
    return cleanup,call

@lru_cache(None)
def table():
    i,j,k,C,L,z,D,Q=ether.tables()
    f=np.where(st.hi,1.,-1.)
    sign=f[i]*f[j]*f[k]
    return i,j,k,np.column_stack((C,sign[:,None]*C)),L,z,D,Q
def trials(x,fn):
    lw,k,a,c,b,lt,ct,bt=fn(x).T
    i,j,l,C,L,z,D,Q=table()
    tri=(x[:,i]*x[:,j]*x[:,l]).real@C
    u=(tri[:,:16]+L*x[:,61:62].real,tri[:,17:33]-L*x[:,61:62].real)
    s=tri[:,16]+L[0,15]*x[:,61].real
    assert abs(s+tri[:,33]-L[0,15]*x[:,61].real).max()<1e-8
    p=(abs(x)**2-1/Q)@D
    r=[np.clip(ether.F(z0,z[0,15]),.25,8) for z0 in (s,-s)]
    logsym=np.log((r[0]+r[1])/2)
    def cols(w,u,ts,c,b):
        v=ether.F(u,z)+p
        y=np.clip(v[:,15],.25,12)
        m=np.clip(v.mean(1),0,9)
        lo=np.clip(np.log(ts)-b,-24,6)
        return np.stack((y,m,a,c,k,np.log(y)-lo,lo-np.clip(logsym-b,-24,6),np.exp(w)),1)
    return np.stack([cols(lw,u[0],r[0],c,b),cols(lt,u[1],r[1],ct,bt)],1)
def score(rows):
    y,m,a,c,k,ell,delta,w=rows.transpose(2,0,1)
    x=w*y
    ell0=np.log(x.sum(1)/np.sum(x*np.exp(-ell),1))
    d=ell0[:,None]-ell
    # Optimization is pointwise within a paired upper bound.
    slope=np.sum(w*d*(y+.26*ell),axis=1)
    curve=np.sum(w*.13*d*d,axis=1)
    theta=np.maximum(0,np.minimum(.886,-slope/np.maximum(2*curve,1e-100)))
    init=theta*(slope+theta*curve)/2
    t=.014272
    sym=t*(y*delta+.13*delta*(2*ell+delta))
    drift=np.maximum(4*(a-.003),0)+np.minimum(c*c/.003,2*abs(c))
    J=drift+t*(a+c)-.446*np.minimum(k,.001)
    avg=lambda f:(w*f).mean(1)
    return np.stack((init,avg(sym),avg(16*m*J),avg(256*J**2)),1)

def draw(rng,n,fn):
    v=rng.random(n)<.5
    x=hidden.node(rng,n)
    x[np.ix_(v,st.hi)]/=np.sqrt(.90)
    z=.5*(1+.90**12*np.exp(2.33*st.norm(x[:,st.hi])))
    return score(trials(x,fn))/z[:,None]
def test():
    rng=np.random.default_rng(7561521520)
    clean,fn=prepare()
    prior,base=orth.prepare()
    try:
        for scale in (.5,1,2,3):
            x=hidden.node(rng,128)*scale
            a=trials(x,fn)
            b=np.stack([orth.trial(x,base),orth.trial(np.where(st.hi,x,-x),base)],axis=1)
            print('scale, eight max differences',scale,abs(a-b).max((0,1)),flush=True)
            assert np.allclose(a,b,rtol=1e-10,atol=1e-11)
        tic=time.time()
        u=np.vstack([draw(rng,256,fn) for _ in range(12)])
        cost=(time.time()-tic)/len(u)*2**22/60
        print('diagnostic averages, projected minutes',u.mean(0),cost,flush=True)
    finally:clean();prior()
if __name__=='__main__':test()
