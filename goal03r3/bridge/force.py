"""Algebraic 123-mode quadrature. G is passive potential gradient, F includes .02."""
import numpy as np
from pathlib import Path
import os, tempfile,ctypes as ct,subprocess,sys
here=Path(__file__).resolve().parent
wave=np.array([(i,j,k) for i in range(-3,4) for j in range(-3,4) for k in range(-3,4)
               if i*i+j*j+k*k<=9])
K=9*(wave*wave).sum(1)
vis=np.isin(K,[9,18,45])
def code(v):return (v+6)@np.array([169,13,1])
i,j=np.triu_indices(123)
s=code(wave[i]+wave[j])
ids,m=np.unique(s,return_inverse=True)
assert len(ids)<=925
a=code(wave)
f=np.searchsorted(a,s)
f=np.where(a[np.minimum(f,122)]==s,f,-1)
tables=[np.ascontiguousarray(p,dtype=np.int32) for p in [
    K,np.column_stack([i,j,m,f,K[i]+K[j]-K[f]]),
    np.searchsorted(ids,code(wave[:,None]-wave[None,:]))]]
idx=(ids[:,None]//np.array([169,13,1]))%13-6

def prepare():
    compiler=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cmd=[str(compiler),'cc'] if compiler.is_file() else [os.environ.get('CC','cc')]
    tmp=tempfile.TemporaryDirectory(prefix='tirg_bridge_',ignore_cleanup_errors=True)
    path=Path(tmp.name)/('eval.dll' if os.name=='nt' else 'eval.so')
    subprocess.run([*cmd,'-O3','-ffp-contract=off','-fno-fast-math','-fPIC','-shared',str(here/'force.c'),'-o',str(path),'-lm'],check=True)
    lib=ct.CDLL(str(path))
    fn=lib.force
    I,P=ct.c_int,ct.c_void_p
    fn.argtypes=[I,P,P,P,P,I,P,P,P,P,P,P,P]
    fn.restype=None
    def moment(x,y,square=False):
        assert x.shape==y.shape and x.shape[1]==123 and len(x)%8==0
        def pack(x):
            r=np.ascontiguousarray(x,dtype=np.complex128)
            return np.ascontiguousarray(r.view(float).reshape(-1,8,123,2).transpose(0,2,3,1))
        def unpack(x):
            return np.ascontiguousarray(x.transpose(0,3,1,2)).view(np.complex128).reshape(len(y),-1)
        a,b=pack(x),pack(y)
        out=np.empty((len(x),3))
        c=[np.zeros_like(a) for _ in range(4)]
        extra=np.empty((len(x)//8,925,2,8)) if square else None
        k,tab,t=[u.ctypes.data for u in tables]
        fn(len(x)//8,a.ctypes.data,b.ctypes.data,k,tab,len(tables[1]),t,
           *(p.ctypes.data for p in c),out.ctypes.data,extra.ctypes.data if square else None)
        ret=(*out.T,*map(unpack,c))
        return (*ret,unpack(extra)[:,:len(ids)]) if square else ret
    moment.library=lib
    return tmp,moment
if __name__=='__main__':
    import pilot as p
    from scipy import fft
    assert np.array_equal(p.k,K)
    rng=np.random.default_rng(334108)
    x=p.aux(rng,128)/np.sqrt(K+2)
    y=(1-.001*(K+2))*x+np.sqrt(.002)*p.aux(rng,128)
    meta,op=prepare()
    u,v,l,g,h,f,J,x2=op(x,y,True)
    t,G,F,w=p.center(x);s,H,*_=p.center(y)
    d=s-t
    ell=(d**3*(s+t)).mean((1,2,3))/24+.00025*(p.norm(G)-p.norm(H))
    grad=p.spec((6*t+4*d)*d**2/12-.0005*p.space(H)*s*s)-.001*(K+1)*H
    square=fft.fftn(t*t,axes=(1,2,3),norm='forward')[:,idx[:,0],idx[:,1],idx[:,2]]
    for key,b,c in [('U',u,(t**4).mean((1,2,3))/24),('Gx',g,G),('Gy',h,H),('F',f,F),
                    ('J',J[:,vis],grad[:,vis]),('l',l,ell),('x^2',x2,square)]:
        err=np.max(abs(b-c))
        print(key,err)
        assert err<1e-11
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(op.library._handle)
    del op
    meta.cleanup()
