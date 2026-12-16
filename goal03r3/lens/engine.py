"""One static Gaussian cubature row and the holomorphic jets used to protect tails."""
from prepare import *
import tempfile,ctypes as ct,subprocess
class Engine:
    def __init__(self,keep=210):
        compiler=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cmd=[str(compiler),'cc'] if compiler.is_file() else [os.environ.get('CC','c++')]
        self.tmp=tempfile.TemporaryDirectory(prefix='lens_',ignore_cleanup_errors=True)
        path=Path(self.tmp.name)/('lens.dll' if os.name=='nt' else 'lens.so')
        subprocess.run([*cmd,'-std=c++17','-fno-exceptions','-fno-rtti','-O3','-ffp-contract=off','-fno-fast-math','-fPIC','-shared',str(base/'evaluate.cpp'),'-o',str(path),'-lm'],check=True)
        self.lib=ct.CDLL(str(path))
        f=self.lib.evaluate
        I,P=ct.c_int,ct.c_void_p
        f.argtypes=[I]*4+[P]*12;f.restype=None
        self.fn=f
        with np.load(base/'forms.npz') as ar:
            z=ar['Z']
            self.w=ar['weight']
            self.LO=ar['LO']
            d=ar['d']
            score=np.linalg.norm(z,axis=1)*np.sqrt(ar['scale'])
            mask=d<4
            mask[np.argsort(-score*(d==4))[:keep]]=True
            self.index=np.flatnonzero(mask)
            self.n=len(self.index)
            pairs=ar['pairs'];cut=ar['cut']
            size=np.diff(cut)
            sel=np.repeat(mask,size)
            ids,index=np.unique(pairs[sel],return_inverse=True)
            pair=np.stack((ids//124,ids%124),axis=1)
            self.p=len(ids)
            cuts=np.cumsum(np.r_[0,size[mask]])
            freq,tab,ll=force.tables
            self.sh,v=np.unique(K,return_inverse=True)
            assert self.p<=7750 and len(self.sh)<=10 and self.sh[1]==9 and len(tab)==7626
            fmt=lambda x:np.ascontiguousarray(x,dtype=np.int32)
            self.info=[freq,fmt(v),a,tab,ll,fmt(pair),fmt(cuts),fmt(index)]
            self.W=ar['wick'][np.ix_(mask,mask)]
            assert not np.any(ar['wick'][np.ix_(mask,~mask)])
            self.z=ar['Z'][mask]
            self.lin=ar['linear'][mask]
            self.shift=ar['shift'][mask]
            self.odd=(d[mask]%2).astype(bool)
            self.mats=[]
            for g in (self.lin,self.z,self.shift):
                self.mats.append(np.column_stack([self.W.T@(g*t[:,None]) for t in (~self.odd,self.odd)]))
            self.labels=d[mask]
    def jet(self,x,dx=None):
        n=len(x)
        assert x.shape==(n,248) and x.dtype==np.complex128 and x.flags.c_contiguous
        yes=dx is not None
        if not yes:dx=x
        assert dx.dtype==x.dtype and dx.shape==x.shape and dx.flags.c_contiguous
        data=np.zeros((n,55,25 if yes else 1),complex)
        pol=np.zeros((n,self.n,35 if yes else 4),complex)
        self.fn(n,int(yes),self.n,self.p,*(z.ctypes.data for z in self.info+[x,dx,data,pol]))
        return data,pol
    def products(self,pol):
        n=len(pol)
        raw=np.split(pol,[5,22,29] if pol.shape[-1]==35 else [1,2,3],axis=-1)
        ds=[]
        for value,U in zip(raw,[*self.mats,self.mats[-1]]):
            l=value.shape[-1]
            m=value.transpose(0,2,1).reshape(n*l,-1)
            out=np.ascontiguousarray(m.real)@U
            if pol.shape[-1]!=4:out=out+1j*(np.ascontiguousarray(m.imag)@U)
            y=out.reshape(n,l,2,64)
            ds.append(y)
        return ds

def sample(rng,n,complex_line=False):
    z=np.ascontiguousarray(np.column_stack([aux(rng,n)/np.sqrt(q),aux(rng,n),rng.normal(size=(n,2))]))
    if not complex_line:return z
    if complex_line=='real':return z,sample(rng,n)
    u=(sample(rng,n)+1j*sample(rng,n))/np.sqrt(2)
    return z,u
def pilot(n):
    e=Engine()
    rng=np.random.default_rng(24414485)
    x,v=sample(rng,n,'real')
    b,c=e.jet(x,v)
    t=.811
    X=x+t*v
    y,z=e.jet(X)
    print('n, retained basis, pairs',n,e.n,e.p)
    print('polynomial error',np.max(abs(b@t**np.arange(b.shape[-1])-y[:,:,0])))
    for a1,a2 in zip(np.split(c,[5,22,29],axis=-1),z.transpose(2,0,1)):
        print('jet error',np.max(abs(a1@t**np.arange(a1.shape[-1])-a2)))
    _,fn=force.prepare()
    g=X[:,:123]
    u=fn(g,g)
    G,F=u[3],u[5]
    D=g*((1-a)/h)-G
    Y=a*g+np.sqrt(2*h)*X[:,123:246]+4*h*(D*X[:,246,None]+F*X[:,247,None])
    ux,uy,l,_,_,_,J=fn(g,Y)
    print('potential, log gate',np.max(abs(ux-y[:,0,0])),np.max(abs(l-y[:,7,0])))
    J[(l>=0)]=0
    mask=K==9
    for d in [-1.,0.,1.]:
        m=g+h*(d*F-G)
        ref=2*h+np.mean(abs(m[:,mask])**2-abs(g[:,mask])**2,axis=1)+h*np.mean((J[:,mask]*(m+Y)[:,mask].conj()).real,axis=1)
        rec=y[:,10:13,0]@np.array([1,d,d*d])+(l<0)*(y[:,13:15,0]@np.array([1,d]))
        print('power',d,np.max(abs(ref-rec)))
    k=4
    tmp=poly.prepare()
    assert np.max(abs(z[:,:,0]@e.W.T-tmp[1](g)[:,e.index]))<1e-11
    for mode in (False,True):
        t=time.perf_counter()
        for _ in range(k):e.jet(x,v if mode else None)
        ms=1000*(time.perf_counter()-t)/(n*k)
        print('complex',mode,'ms/node',ms)
if __name__=='__main__':pilot(64)
