"""Local, stateless quadrature. Table interface adapted from goal03r3/weakdual/hidden/field.py."""
from quad import *
import time
from scipy.special import rel_entr
here=Path(__file__).resolve().parent
V=np.where(np.isin(K,[27,81]),-1.,1.)
T=np.where(K==45,1.,-1.)
import subprocess,tempfile,ctypes as ct
wave=st.wave
def prepare():
    cc=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    compiler=[str(cc),'cc'] if cc.exists() else [os.environ.get('CC','cc')]
    stage=tempfile.TemporaryDirectory(prefix='tirg_invisible_',ignore_cleanup_errors=True)
    path=Path(stage.name)/('kernel.dll' if os.name=='nt' else 'kernel.so')
    subprocess.run([*compiler,'-O3','-fno-fast-math','-ffp-contract=off','-fPIC','-shared',
                    str(here/'orient.c'),'-o',str(path),'-lm'],check=True)
    lib=ct.CDLL(str(path))
    fn=lib.points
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
        out=np.empty((len(x)//8,4,8,248))
        fn(len(x)//8,a.ctypes.data,*args,out.ctypes.data)
        return out.transpose(1,0,2,3).reshape(4,-1,248)
    def bundle(x,g):
        assert g.shape[0]==len(x) and g.shape[2]==123 and len(x)%8==0 and arrays
        m=g.shape[1]
        a=np.ascontiguousarray(x.reshape(-1,8,123).view(float).reshape(-1,8,123,2).transpose(0,2,3,1))
        b=np.ascontiguousarray(g.view(float).reshape(-1,8,m,123,2).transpose(0,2,3,4,1))
        out=np.empty((len(x)//8,m,8,4))
        many(len(x)//8,m,a.ctypes.data,b.ctypes.data,*args,out.ctypes.data)
        return out.transpose(0,2,1,3).reshape(-1,m,4)
    def cleanup():
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(lib._handle)
        stage.cleanup()
    return cleanup,call,bundle

def directions(data):
    M,N=data[:,:,2:125],data[:,:,125:]
    D=M-N
    return D,N
def basis(D,N):
    vec=np.concatenate([D,N[1:]-N[0]])
    b=[]
    low=np.inf
    for x in vec:
        v=x.copy()
        for _ in range(2):
            for u in b:
                v-=u*np.sum(u*v,axis=1)[:,None]
        norm=np.linalg.norm(v,axis=1)
        low=min(low,norm.min())
        b.append(v/norm[:,None])
    b=np.stack(b,1)
    assert low>1e-9 and np.max(np.abs(b@b.transpose(0,2,1)-np.eye(7)))<1e-11
    return b,low

def trial(x):
    i,j,k,C,L,z,E,Q=ether.tables()
    s=(x[:,i]*x[:,j]*x[:,k]).real
    u=np.stack([(s*(a[i]*a[j]*a[k]))@C for a in (1+0*T,T,V,T*V)])
    f=np.array([1.,-1.,1.,-1.])[:,None,None]*x[:,61:62].real
    w=ether.F(u[:,:,:16]+L*f,z)+(abs(x)**2-1/Q)@E
    r=ether.F(u[:,:,16]+L[0,15]*f[:,:,0],z[0,15])
    return w,r
def gates(rng,x,fn,m):
    n=len(x)
    if m==0:
        z=fourier(rng.normal(size=(n,1,123)))
        s=np.inf
    else:
        D,N=directions(fn[1](x))
        b,s=basis(D,N)
        z=rng.normal(size=(n,m,123))
        z-=z@b.transpose(0,2,1)@b
        z=fourier(rng.normal(size=(n,1,7))@b+np.concatenate([z,-z],1))
    a=fn[2](x,z)
    return a.transpose(2,0,1),s,z
def check(fn):
    rng=np.random.default_rng(13869050)
    for gain in [.7,1.,1.8]:
        x=gain*fourier(rng.normal(size=(32,123)))/np.sqrt(K+1.6)
        data=fn[1](x)
        D,N=directions(data)
        P,Q,D1,N1=inputs(x,V)
        w,r=trial(x)
        p=np.exp(data[:,:,0])*np.clip(w[:,:,15],.25,12)
        q=np.exp(data[:,:,1])*np.clip(r,.25,8)
        assert max(np.max(abs(a-b)) for a,b in ((p,P),(q,Q),(D,D1),(N,N1)))<1e-10
        for k,a in enumerate((1,T,V,T*V)):
            u,t=ether.trials(a*x)
            assert max(np.max(abs(u-w[k])),np.max(abs(t-r[k])))<1e-9
        (lw,A,B,C),s,z=gates(rng,x,fn,2)
        assert np.max(abs(lw-data[0,:,0,None]))<1e-10
        def ref(v):
            y=x+.001*(fourier(D1[0]+N1[0])/np.sqrt(.00025)-(K+1)*x)+np.sqrt(.002)*z[:,0]
            _,a,g,b,h=st.action(x*v)
            _,c,i,d,j=st.action(y*v)
            def gate(a,g,c,i):
                return a-c+.5*st.dot(v*(y-x),g+i-(K+1)*v*(x+y))+.00025*(st.norm(g)-st.norm(i))
            return gate(a,g,c,i),gate(b,h,d,j)-.00025*(st.norm(h-(K+1)*x*v)-st.norm(j-(K+1)*y*v))
        a,b=ref(1)
        _,c=ref(V)
        errors=np.max(np.abs(np.stack((A[:,0]-a,B[:,0]-b,C[:,0]-c,lw[:,0]-data[0,:,0]))),1)
        print('gain, rank min, gate errors',gain,s,errors,flush=True)
        assert np.max(errors)<1e-9
def test(fn):
    rng=np.random.default_rng(31415925)
    check(fn)
    for m in (0,1,4,12):
        timing=time.time()
        cost=[]
        for i in range(40):
            x=fourier(rng.standard_normal((128,123)))/np.sqrt(K+1.6)
            (lw,A,B,C),s,z=gates(rng,x,fn,m)
            v=np.clip(ether.trials(x)[0].mean(1),0,9)
            p=np.exp(np.minimum(A,0))
            q=np.clip(np.exp(-.0025*np.logaddexp(0,-(B+C)/.005)),.1,.999935)
            g=np.mean(rel_entr(p,q)+rel_entr(1-p,1-q),1)
            h=np.mean(rel_entr(1-p,1-q),1)-rel_entr((1-p).mean(1),(1-q).mean(1))
            cost.append(16*np.exp(lw[:,0,None])*np.stack([v*g,g*g,v*h,(g-h)**2,g],1)/.627)
        a=np.vstack(cost)
        print('pairs, microseconds per center, full/square/saving/square/coarse',m,(time.time()-timing)*1e6/len(a),a.mean(0),flush=True)
if __name__=='__main__':
    fn=prepare()
    try:test(fn)
    finally:fn[0]()
