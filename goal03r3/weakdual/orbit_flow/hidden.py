"""Static score of a hidden orientation at the first camera time."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import sys,time,subprocess,ctypes as ct,tempfile
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'visible/profile'))
import ether
from ether import np,K,wave,st
def prepare():
    cc=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    compiler=[str(cc),'cc'] if cc.exists() else [os.environ.get('CC','cc')]
    stage=tempfile.TemporaryDirectory(prefix='tirg_invisible_',ignore_cleanup_errors=True)
    path=Path(stage.name)/('kernel.dll' if os.name=='nt' else 'kernel.so')
    subprocess.run([*compiler,'-O3','-fno-fast-math','-ffp-contract=off','-fPIC','-shared',
                    str(here/'profile_extension.c'),'-o',str(path),'-lm'],check=True)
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

def node(rng,n):
    x=rng.normal(size=(n,123))
    z=(x[:,:61]+1j*x[:,62:])/np.sqrt(2)
    return np.concatenate((z,x[:,61:62],z[:,::-1].conj()),axis=1)/np.sqrt(K+1.6)

def values(x,fn):
    lw,A,a,c,b=fn(x).T
    i,j,k,C,L,z,D,Q=ether.tables()
    v=(x[:,i]*x[:,j]*x[:,k]).real@C
    t=v[:,16]+L[0,15]*x[:,61].real
    p=ether.F(v[:,:16]+L*x[:,61,None].real,z)+(abs(x)**2-1/Q)@D
    f=ether.F(t,z[0,15])
    g=ether.F(-t,z[0,15])
    plus,minus=[np.clip(d,.25,8) for d in (f,g)]
    u=np.clip(p[:,15],.25,12)
    ell=np.log(u)-np.clip(np.log(plus)-b,-24,6)
    return np.stack([np.exp(lw),A,a,c,u,p.mean(1),ell,(plus-minus)/(plus+minus)],axis=1)

def checks(x,fn):
    from scipy.fft import fftn,ifftn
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
    _,V,*_=st.action(np.where(st.hi,x,-x))
    direct=np.column_stack([.3*st.norm(x)-U,(U-V)/2,.00025*st.norm(G0),.0005*st.dot(G0,F-G0-G+J),W-U])
    print('FFT check',np.abs(fn(x)-direct).max(0),flush=True)
    assert np.allclose(fn(x),direct,rtol=1e-10,atol=1e-9)
    rec=values(x,fn)
    t=ether.trials(np.where(st.hi,x,-x))[1]
    u,v=np.clip(ether.trials(x)[1],.25,8),np.clip(t,.25,8)
    assert abs(rec[:,-1]-(u-v)/(u+v)).max()<1e-9

def score(rec,g=1.,k=.09,C=.13,D=55.):
    w,A,a,c,u,m,ell,t=rec.T
    psi=np.clip(-A,-k,k)
    Q=g*psi*(1-t)-g*g*psi**2/2
    J=(1.138*g*k*(np.minimum(abs(c),2)+2*np.maximum(2*a-.008,0))
       +(g*k)**2*((1-np.minimum(2*a,.008))**(-32)-1)/32)
    base=-u*Q
    transfer=16*np.clip(m,0,9)*J
    return w[:,None]*np.stack([base,C*Q*(Q-2*ell),transfer,16*D*J**2],axis=1)

def pilot():
    from itertools import product
    rng=np.random.default_rng(144934077016)
    clean,fn=prepare()
    try:
        for s in (1,2,4):
            checks(node(rng,96)*s,fn)
        tic=time.time()
        rec=np.vstack([values(node(rng,512),fn) for i in range(48)])
        print('rows, seconds, signed and RMS inputs',len(rec),time.time()-tic,rec.mean(0),np.sqrt((rec**2).mean(0)))
        for g,k in product((.7,.9,1.1,1.3),(.08,.1,.12,.14)):
            C=.13
            D=85
            tests=score(rec,g,k,C,D)
            x=tests.sum(1)
            total=x.mean()/rec[:,0].mean()+16*(.027)**2/(4*D)
            print('g, k, C, D, combined, components, stderr forecast, maximum',g,k,C,D,total,tests.mean(0)/rec[:,0].mean(),x.std()/2048/rec[:,0].mean(),x.max(),flush=True)
    finally:clean()
if __name__=='__main__':pilot()

