"""The rank-preserving contraction of the final physical cubic drift."""
from sixgram2 import *
class Tab(ct.Structure):
    _fields_=[('cap',ct.c_int),('used',ct.c_int),('keys',ct.c_void_p),('head',ct.c_void_p),('V',ct.c_void_p)]
    def __init__(self,n,d):
        self.x=np.empty(n,np.uint64);self.h=np.zeros(2*n,np.int32);self.z=np.zeros((n,d))
        super().__init__(n,0,self.x.ctypes.data,self.h.ctypes.data,self.z.ctypes.data)
@contextmanager
def lib():
    with tempfile.TemporaryDirectory(prefix='tirg-exchange-')as wd:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        dest=Path(wd)/('x.dll'if os.name=='nt'else'x.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(pairhome/'exchange.c'),'-o',str(dest)],cwd=wd,check=True)
        dll=ct.CDLL(str(dest))
        p=ct.c_void_p;ii=ct.c_int
        dll.start.argtypes=[ii]*3+[p]*3
        dll.erase.argtypes=[p,ii,p,p]
        dll.restore.argtypes=[p]*3
        dll.norm.argtypes=[p]*2
        try:yield dll
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(dll._handle)
def init(dll,E,d):
    G=sym[list(f.stab(E))]
    xyz=np.ascontiguousarray(f.ix@np.array([1,64,4096]),np.int32)
    p=-sum(int(xyz[idx[b]])for b in E)
    assert dll.start(d,len(G),p,G.ctypes.data,xyz.ctypes.data,iv.ctypes.data)==0
def erase(dll,E,d,rows,cap):
    init(dll,E,d)
    R=Tab(cap,d);words=0
    for ids,X in rows:
        assert X.flags.c_contiguous and ids.flags.c_contiguous and X.dtype==np.float64 and ids.dtype==np.uint64
        assert X.shape==(len(ids),d)
        k=dll.erase(ct.byref(R),len(ids),ids.ctypes.data,X.ctypes.data)
        assert k==0,k
        words+=len(ids)
    print(code(E),'contracted',words,R.used,file=sys.stderr,flush=True)
    return R
def restore(dll,R,d,cap):
    tab=Tab(cap,d)
    n=ct.c_uint64(0)
    rc=dll.restore(ct.byref(R),ct.byref(tab),ct.byref(n))
    assert rc==0,rc
    G=np.zeros((d,d))
    assert dll.norm(ct.byref(tab),G.ctypes.data)==0
    return n.value,tab,G+np.tril(G,-1).T
def blocks(P,B):
    T=P.time.transpose(0,2,1)@B.T
    for ids,k,w,X in P.blocks():
        U=np.empty((len(ids),len(B)))
        for i in np.unique(k):
            j=k==i;U[j]=X[j]@T[i]
        yield ids,U
def case(dll,folder,E):
    P=Pairs6(E,folder)
    B=np.load(folder/('low6_'+code(E)+'.npz'))['B']
    d=len(B)
    R=erase(dll,E,d,blocks(P,B),5600000)
    del P
    visits,tab,G=restore(dll,R,d,5000000)
    energy=np.einsum('it,ij,jt->t',B,G,B)
    assert np.min(energy)>-1e-14
    total=np.sqrt(np.maximum(energy,0)).reshape(-1,10).sum(axis=0)@f.Nodes(10).w
    print(code(E),'exchange',visits,tab.used,total,flush=True)
    return dict(d=d,rows=R.used,visits=visits,out=tab.used,gram=G.tolist(),total=total,energy=energy.tolist())
def run(folder,select):
    with lib()as dll:
        by={code(E):E for E in groups()if len(E)==2}
        for s in select or ['dc','ac','dd','da']:
            path=folder/('x6_'+s+'.json')
            if path.exists():continue
            data=case(dll,folder,by[s])
            with path.open('x')as fp:json.dump(data,fp,separators=(',',':'))
if __name__=='__main__':run(Path(sys.argv[1]),sys.argv[2:])
