"""Exact shell-pair test data by sparse real Fourier sums."""
from pilot_signs import here,trial,dual,tau,ether,st,hidden,prepare,trials,np,indices
from spectral import fit,assess,budget
from hidden import os,ct,subprocess,tempfile,Path
import time

def compile_kernel():
    cc=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    compiler=[str(cc),'cc'] if cc.exists() else [os.environ.get('CC','cc')]
    stage=tempfile.TemporaryDirectory(prefix='tirg_sign_',ignore_cleanup_errors=True)
    path=Path(stage.name)/('field.dll' if os.name=='nt' else 'field.so')
    subprocess.run([*compiler,'-O3','-fno-fast-math','-ffp-contract=off','-fPIC','-shared',
        str(here/'field.c'),'-o',str(path),'-lm'],check=True)
    lib=ct.CDLL(str(path))
    fn=lib.field
    P,I=ct.c_void_p,ct.c_int
    fn.argtypes=I,P,P,I,P,P,I,I,P
    fn.restype=None
    wave=st.wave
    def code(w):return (w+6)@np.array([169,13,1])
    i,j=np.triu_indices(123)
    ids,m=np.unique(code(wave[i]+wave[j]),return_inverse=True)
    assert len(ids)==829
    table=np.column_stack([i,j,m,st.hi[i].astype(int)+st.hi[j]])
    def label(a):
        q=np.searchsorted(ids,code(a))
        assert np.array_equal(ids[q],code(a))
        return q
    h,a,b,_,_=indices()
    sh=np.column_stack([h,122-h,label(2*wave[h]),label(-2*wave[h])])
    A,B=h[a],h[b]
    pair=np.column_stack([A,B,label(wave[A]+wave[B]),label(wave[A]-wave[B])])
    arrays=[np.ascontiguousarray(v,np.int32) for v in (table,sh,pair)]
    def call(x):
        assert x.shape[1]==123 and len(x)%8==0
        v=np.ascontiguousarray(x.reshape(-1,8,123).view(float).reshape(-1,8,123,2).transpose(0,2,3,1))
        out=np.empty((len(x),69))
        q,r,s=[u.ctypes.data for u in arrays]
        fn(len(x)//8,v.ctypes.data,q,len(table),r,s,len(ids),len(ids)//2,out.ctypes.data)
        return out
    def cleanup():
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(lib._handle)
        stage.cleanup()
    return cleanup,call

def frame(x,fn):
    i,j,k,C,L,z,D,Q=ether.tables()
    z=z[0,15]
    out=fn(x)
    u,v,b=out[:,:3].T
    w=np.exp(.3*st.norm(x)[:,None]-out[:,:2])
    signs=np.where(st.hi,1.,-1.)
    coeff=np.stack((C[:,15],C[:,15]*(signs[i]*signs[j]*signs[k]),C[:,16]),1)
    vals=(x[:,i]*x[:,j]*x[:,k]).real@coeff+x[:,61:62].real*L[0,15]*np.array([1.,-1.,1.])
    rad=(abs(x)**2-1/Q)@D[:,15]
    y=np.clip(ether.F(vals[:,:2],z)+rad[:,None],.25,12)
    t=np.clip(ether.F(vals[:,2:3]*np.array([1.,-1.]),z),.25,8)
    lo=np.clip(np.log(t)+out[:,:2]-b[:,None],-24,6)
    delta=lo-np.clip(np.log(t.mean(1))[:,None]+out[:,:2]-b[:,None],-24,6)
    zero=np.zeros_like(y)
    zc=np.stack((y,zero,zero,zero,zero,np.log(y)-lo,delta,w),axis=2)
    y,w,ell,sym=trial(zc)
    slope=(ell+tau*sym)/(1+tau)
    v=dual(y,slope,2.3)
    ref=np.minimum(1.1,t.mean(1)*np.exp(.3*st.norm(x)-b))
    return np.stack((y,w,slope,v),2),out[:,3:],ref

def score(x,fn):
    a,b,c=frame(x,fn)
    return assess(a,fit(b,.015,total=.065,rounds=4),c,.015)
def test():
    f,base=prepare()
    g,fn=compile_kernel()
    rng=np.random.default_rng(81452947624)
    try:
        for s in (.5,1,2,3):
            x=hidden.node(rng,128)*s
            A=budget(x,base)
            B=frame(x,fn)
            print('scale',s,'discrepancies',*[np.max(abs(a-b)) for a,b in zip(A,B)])
            assert all(np.allclose(a,b,atol=2e-10,rtol=1e-10) for a,b in zip(A,B))
        start=time.time()
        vals=np.vstack([score(hidden.node(rng,256),fn) for j in range(24)])
        print('diagnostic averages and single-worker minutes',vals.mean(0),(time.time()-start)/len(vals)*2**22/60)
    finally:f();g()
if __name__=='__main__':test()

