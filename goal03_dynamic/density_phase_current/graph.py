"""Whole translation and cubic invariant degree-six response, including the exchange block."""
from phase_input import *
import ctypes as ct, tempfile,os,subprocess
from contextlib import contextmanager
from scipy.sparse.linalg import LinearOperator,gmres
@contextmanager
def library(src='graph'):
    with tempfile.TemporaryDirectory(prefix='tirg-phase-')as td:
        p=Path(td);lib=p/(Path(src).name+('.dll'if os.name=='nt'else'.so'))
        zig=p.parent/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        subprocess.run(cc+['-O3','-shared','-fPIC',str(project/(src+'.c')),'-o',str(lib)],cwd=td,check=True)
        a=ct.CDLL(str(lib));P=ct.c_void_p
        a.init.argtypes=[P]*3
        ip=lambda v:np.array(v,'i4').tobytes()
        assert a.init(ip(c.w),ip(c.q),b''.join(t[:123]for t in c.trans))==0
        a.setup.argtypes=[ct.c_int,P,ct.c_double,ct.c_double]
        a.dump.argtypes=[P]*4
        a.buildgraph.argtypes=[P]
        a.operate.argtypes=[P,P];a.operate.restype=None;a.cleanup.restype=None
        a.adjoint.argtypes=[P,P];a.adjoint.restype=None
        try:yield a
        finally:
            a.cleanup()
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(a._handle)
class Graph:
    def __init__(self,a):
        self.a=a
        z=st.Matrix()
        self.m=m=len(z.cols)-1
        cols=z.cols[1:]
        data=b''.join(t.ljust(7,b'\0')+bytes([len(t)])for t in cols)
        n=self.n=a.setup(m,data,float(c.S.bias),float(c.S.lin))
        assert n==m+165966,n
        A=np.empty((n-m,8),'u1')
        self.w,self.q,self.o=arrays=[np.empty(n)for _ in range(3)]
        assert a.dump(*(x.ctypes.data for x in [A,*arrays]))==m
        self.words=cols+[bytes(t[:6]) for t in A]
        self.index={h:i for i,h in enumerate(self.words)}
        assert len(self.index)==n
        tab=np.array([x/c.B for x in z.table])
        self.mat=st.r.csc_matrix((tab[z.codes],z.inds,z.ptr),shape=(m+1,m))
        self.lhs=self.w/np.sqrt(self.q)
        self.rhs=1/(self.w*np.sqrt(self.q))
        k=np.zeros(3,'i4')
        v=a.buildgraph(k.ctypes.data);assert v==0,v
        self.size=k.tolist()
        print('graph',n,self.size,flush=True,file=sys.stderr)
    def apply(self,x):
        x=np.ascontiguousarray(x)
        assert x.dtype==np.float64 and x.shape==(self.n,)
        y=np.empty(self.n)
        a=self.mat@x[:self.m]
        y[:self.m]=a[1:]
        self.a.operate(x.ctypes.data,y.ctypes.data)
        return a[0],y
    def transpose(self,x,one=0.):
        x=np.ascontiguousarray(x)
        assert x.dtype==np.float64 and x.shape==(self.n,)
        y=np.empty(self.n)
        y[:self.m]=self.mat.T@np.r_[one,x[:self.m]]
        self.a.adjoint(x.ctypes.data,y.ctypes.data)
        return y
    def vec(self,P):
        out=np.zeros(self.n)
        for h,x in P.items():
            if h:out[self.index[h]]=float(x)
        return out
    def test(self):
        for n in (4,5,6):
            words=[h for h in self.words if len(h)==n]
            for p in (0,len(words)//3,len(words)-1):
                h=words[p]
                b=self.vec({h:1})
                v=c.column(h)
                ref=self.vec({k:a/c.B for k,a in v.items()if len(k)<=6})
                t,y=self.apply(b)
                np.testing.assert_allclose(y,ref,atol=1e-11,rtol=2e-12)
                assert abs(t-v.get(b'',0)/c.B)<1e-11
            print('column',n,'ok',file=sys.stderr,flush=True)
    def solve(self,P):
        b=self.vec(P)
        def mat(x):return -self.lhs*self.apply(x*self.rhs)[1]
        op=LinearOperator((self.n,self.n),mat,dtype='d')
        res=[]
        y,info=gmres(op,self.lhs*b,rtol=1e-11,atol=0.,restart=22,maxiter=12,callback=res.append,callback_type='pr_norm')
        assert info==0,info
        x=y*self.rhs
        mu,d=self.apply(x)
        value=mu+P.get(b'',0.)
        note=dict(mean=value,iters=len(res),defect=float(np.linalg.norm(self.lhs*(d+b))),
               energy=float(np.linalg.norm(y)),six_energy=float(np.linalg.norm(y[self.m:])))
        print(note,flush=True,file=sys.stderr)
        return x,note
def prepare():
    for i,p in zip('acd',sources()):
        if i!='d':yield i,p
    sys.path.insert(0,str(project.parent/'density_power_current'))
    import static
    for i in ('ad','ac','dc','ae'):
        yield i,{k:float(v)*1e6 for k,v in static.source(i).items()}
def main(dest):
    with library()as a:
        G=Graph(a)
        if '--test'in sys.argv:G.test()
        out={};v={}
        for name,p in prepare():
            print(name,file=sys.stderr,flush=True)
            v[name],out[name]=G.solve(p)
        if dest:
            with (dest/'solution.npz').open('xb')as fp:np.savez(fp,**v)
        return dict(size=G.size,results=out)
if __name__=='__main__':print(json.dumps(main(Path(sys.argv[1])if len(sys.argv)>1 and not sys.argv[1].startswith('--')else None),indent=1))
