"""The tilted single-field test. All samples are auxiliary static integrals."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
for f in ('lens','weakdual','adjoint'):sys.path.insert(0,str(here.parent/f))
from primary import *
import lensweak as weak
import engine as lens
Q=K+2.
def draw(rng,m,jets=False):
    w=lens.sample(rng,m,jets)
    for z in (w if jets else [w]):
        z[:,:123]*=np.sqrt(q/Q)
    return w
import tempfile,ctypes as ct,subprocess
class Pupil:
    def __init__(self,keep=210):
        compiler=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cmd=[str(compiler),'cc'] if compiler.is_file() else [os.environ.get('CC','c++')]
        self.tmp=tempfile.TemporaryDirectory(prefix='lens_',ignore_cleanup_errors=True)
        path=Path(self.tmp.name)/('lens.dll' if os.name=='nt' else 'lens.so')
        subprocess.run([*cmd,'-std=c++17','-fno-exceptions','-fno-rtti','-O3','-mavx2','-ffp-contract=off','-fno-fast-math','-fPIC','-shared',str(here/'tilt.cpp'),'-o',str(path),'-lm'],check=True)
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
            assert self.p<=4100 and len(self.sh)<=10 and self.sh[1]==9 and len(tab)==7626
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
        assert x.shape==(n,248) and x.dtype==np.complex128 and n%4==0
        yes=dx is not None
        def pack(x):
            y=np.ascontiguousarray(x).view(float).reshape(n//4,4,248,2)
            return np.ascontiguousarray(y.transpose(0,2,3,1))
        def raw(ncol):return np.zeros((n//4,ncol,2,4))
        def unpack(a):return np.ascontiguousarray(a.transpose(0,3,1,2)).view(complex).reshape(n,-1)
        dep,wide=(19,43) if yes else (1,4)
        values,pol=raw(dep*55+123),raw(self.n*wide)
        sx=pack(x)
        sg=pack(dx) if yes else sx
        self.fn(n//4,int(yes),self.n,self.p,*(z.ctypes.data for z in self.info+[sx,sg,values,pol]))
        d=unpack(values)
        return d[:,:55*dep].reshape(n,55,dep),unpack(pol).reshape(n,self.n,wide),d[:,55*dep:]
    def products(self,pol):
        n=len(pol)
        raw=np.split(pol,[5,18,31] if pol.shape[-1]==43 else [1,2,3],axis=-1)
        ds=[]
        for value,U in zip(raw,[*self.mats,self.mats[-1]]):
            l=value.shape[-1]
            m=value.transpose(0,2,1).reshape(n*l,-1)
            out=np.ascontiguousarray(m.real)@U
            if pol.shape[-1]!=4:out=out+1j*(np.ascontiguousarray(m.imag)@U)
            y=out.reshape(n,l,2,64)
            ds.append(y)
        return ds


def test():
    env=Pupil()
    rng=np.random.default_rng(15746815)
    x,g=draw(rng,32,'real')
    start=time.perf_counter()
    for _ in range(6):b,c,G0=env.jet(x,g)
    print('ms per complex expansion',1e3*(time.perf_counter()-start)/192)
    t=.811
    X=x+t*g
    start=time.perf_counter()
    for _ in range(6):d,e,G=env.jet(X)
    print('ms per real node',1e3*(time.perf_counter()-start)/192)
    print('static jets',np.max(abs(b@t**np.arange(19)-d[:,:,0])))
    for a1,a2 in zip(np.split(c,[5,18,31],axis=-1),e.transpose(2,0,1)):
        print('orbital jet',np.max(abs(a1@t**np.arange(a1.shape[-1])-a2)))
    _,fn=force.prepare()
    p=X[:,:123]
    _,_,_,gp,_,F,_=fn(p,p)
    print('passive G',np.max(abs(gp-G)))
    m=p-h*gp
    Y=m+np.sqrt(2*h)*X[:,123:246]+np.sqrt(8.)*h*F*X[:,247,None]
    ux,uy,l,_,_,_,J=fn(p,Y)
    print('log gate',np.max(abs(l-d[:,7,0])))
    print('s',np.max(abs(scalar(Y-m,F)*.5-d[:,6,0])))
    get=poly.prepare()[1]
    def f(x):return get(x)[:,env.index]
    r=f(p)
    perturb=lambda u:f((m+u*F)/a)
    derivative=(8*(perturb(.25)-perturb(-.25))-(perturb(.5)-perturb(-.5)))/3
    print('four slots')
    for i,y in enumerate((r,f(Y)-r,perturb(0)-r,derivative)):print(i,np.max(abs(e[:,:,i]@env.W.T-y)))
if __name__=='__main__':test()

