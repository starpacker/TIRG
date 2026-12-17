"""Exact shell indexing for the sparse quadrature integrand."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'orbit'))
import static as st
from static import np,K,wave,h
from pathlib import Path
import tempfile,os,subprocess,ctypes as ct

root=Path(__file__).resolve().parent
def prepare():
    folder=Path(tempfile.gettempdir())
    cc=folder/'tirg22zig/ziglang/zig.exe'
    compiler=[str(cc),'cc'] if cc.exists() else [os.environ.get('CC','cc')]
    stage=tempfile.TemporaryDirectory(prefix='tirg_profile_',ignore_cleanup_errors=True)
    path=Path(stage.name)/('kernel.dll' if os.name=='nt' else 'kernel.so')
    subprocess.run([*compiler,'-O3','-fno-fast-math','-ffp-contract=off','-fPIC','-shared',str(root/'profile.c'),'-o',str(path),'-lm'],check=True)
    lib=ct.CDLL(str(path))
    fn=lib.evaluate
    P,I=ct.c_void_p,ct.c_int
    fn.argtypes=I,P,P,P,P,I,P,P,P,P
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
    def call(x,y):
        assert x.shape==y.shape and x.shape[1]==123 and len(x)%8==0
        def pack(x):
            return np.ascontiguousarray(x.reshape(-1,8,123).view(float).reshape(-1,8,123,2).transpose(0,2,3,1))
        a,b=pack(x),pack(y)
        out=np.empty((len(x),6))
        k,t,i,d,l=[z.ctypes.data for z in arrays]
        fn(len(x)//8,a.ctypes.data,b.ctypes.data,k,t,len(tables),i,d,l,out.ctypes.data)
        return out
    tables=table
    def cleanup():
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(lib._handle)
        stage.cleanup()
    return cleanup,call

sys.path.insert(0,str(root.parents[1]/'weakdual'))
import lensweak as weak
from functools import lru_cache
from scipy.special import rel_entr

def pair(rng,n):
    a=rng.normal(size=(2*n,123))
    z=(a[:,:61]+1j*a[:,62:])/np.sqrt(2)
    u,v=np.concatenate((z,a[:,61:62],z[:,::-1].conj()),axis=1).reshape(2,n,123)
    return u/np.sqrt(K+1.6),v

def checkdirect(x,xi):
    def active(s):
        f=st.space(s)
        return .01*(2*st.spec(f*st.space(s*K))[:,st.ix]-K*st.spec(f*f)[:,st.ix])
    def clip(v):
        return v/np.maximum(1,np.sqrt(st.norm(v))/7.5)[:,None]
    F=active(x)
    xp=x.copy()
    xp[:,st.hi]=0
    G0=active(xp)
    G0[:,st.hi]=0
    G0[:,61]=F[:,61]
    F,G0=clip(F),clip(G0)
    _,U,G,W,J=st.action(x)
    sc=np.where(K==0,1.1,1.0001)
    y=x+h*(F-G)+np.sqrt(2*h)*xi*sc
    _,V,A,Z,B=st.action(y)
    def gate(U,V,G,A):
        return U-V+st.dot(y-x,G+A-st.Q*(x+y))/2+h/4*(st.norm(G)-st.norm(A))
    lr=.5*st.dot(xi,xi*(1-sc*sc))
    return np.column_stack([.3*st.norm(x)-U,W-U,h/4*st.norm(J-G+F-G0),lr,gate(U,V,G,A),gate(W,Z,J,B)])

@lru_cache(None)
def tables():
    i,j,k,C,L,z,D,Q=weak.tables()
    assert np.array_equal(weak.tables()[-1],K+2.67010586735269)
    # Γ projection of u on column 15. Ordered powers are real.
    v=np.column_stack((i,j,k))
    occ=np.where(st.hi[v],np.minimum(v,122-v),61)
    keep=(np.bitwise_xor.reduce(np.left_shift(np.int64(1),occ),axis=1)==1<<61)
    ext=np.column_stack((C[:,:16],C[:,15]*keep))
    return i,j,k,ext,L[None,:16],z[None,:16],D[:,:16],Q

def F(u,z):
    return 1+u+(.5*u*u-z/2)+(u**3-3*z*u)/6+(u**4-6*z*u*u+3*z*z)/24

def trials(x):
    i,j,k,C,L,z,D,Q=tables()
    v=(x[:,i]*x[:,j]*x[:,k]).real@C
    t=v[:,16]+L[0,15]*x[:,61].real
    u=v[:,:16]+L*x[:,61,None].real
    p=F(u,z)+(abs(x)**2-1/Q)@D
    return p,F(t,z[0,15])

def gate(A,B,width=.003,floor=.001,miss=.0001):
    p=np.exp(np.minimum(A,0))
    q=np.clip(np.exp(-width*np.logaddexp(0,-B/width)),floor,1-miss)
    return rel_entr(p,q)+rel_entr(1-p,1-q)

params0=(.13,1.7,.0025,.1,.000065)
def profile(x,data,params=params0,trial=None):
    C,D,width,floor,miss=params
    lw,b,e,lr,A,B=data.T
    w=np.exp(lw)
    R=(1.1*1.0001**122)*np.exp(lr)
    U,V=trials(x) if trial is None else trial
    t=np.clip(V,.25,8)
    u=np.clip(U[:,15],.25,12)
    v=np.clip(U.mean(1),0,9)
    r=np.clip(np.log(t)-b,-24,6)
    ell=np.log(u)-r
    cost=w*(u*(ell-1)+np.maximum(0,u-2*u*u))+np.exp(lw-b)*t
    fee=w*C*ell**2
    d=gate(A,B,width,floor,miss)
    trans=16*w*v*e
    flag=16*w*v*R*d
    pen=16*w*D*(e**2+R*(2*e+d)*d)
    return np.column_stack([cost,fee,trans,flag,pen])

def pilot():
    import time
    cleanup,fn=prepare()
    rng=np.random.default_rng(123992)
    try:
        for scale in [1.,2.,4.]:
            x,y=pair(rng,128)
            x*=scale
            u,v=fn(x,y),checkdirect(x,y)
            print('check',scale,abs(u-v).max(0))
            assert np.allclose(u,v,rtol=1e-10,atol=1e-9)
            a,b=trials(x)
            assert np.allclose(a,1+weak.density(x)[:,:,:16].sum(1),rtol=1e-10,atol=1e-9)
        t=time.perf_counter()
        rows=[]
        for _ in range(64):
            x,y=pair(rng,256)
            rows.append(profile(x,fn(x,y)))
        s=np.concatenate(rows)
        print('microsec',1e6*(time.perf_counter()-t)/len(s))
        print('means upper diagnostics',s.mean(0)/.615,'max',s.max(0),'max total',s.sum(1).max())
    finally:cleanup()
if __name__=='__main__':pilot()
