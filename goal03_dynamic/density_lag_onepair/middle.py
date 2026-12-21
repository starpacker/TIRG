"""Central D4: group by actual survivor orbits, regenerate all pairs, add drift and lower ranks."""
from merge import *
@contextmanager
def middlelib():
    with tempfile.TemporaryDirectory(prefix='tirg-mid6-')as wd:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        lib=Path(wd)/('p.dll'if os.name=='nt'else'p.so')
        file=Path(wd)/'sum.c'
        file.write_bytes((owner.parent/'density_lag_two/exchange.c').read_bytes()+b'\n'+(owner/'post.c').read_bytes())
        subprocess.run(cc+['-O3','-shared','-fPIC',str(file),'-o',str(lib)],cwd=wd,check=True)
        dll=ct.CDLL(str(lib))
        p,j=ct.c_void_p,ct.c_int
        dll.start.argtypes=[j]*3+[p]*3
        dll.erase.argtypes=[p,j,p,p]
        dll.restore.argtypes=[p,p,p]
        dll.norm.argtypes=[p,p]
        dll.post6.argtypes=[p,j,j,p,p,ct.c_double,p]
        try:yield dll
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(dll._handle)
class Table(ct.Structure):
    _fields_=[('cap',ct.c_int),('used',ct.c_int),('ids',ct.c_void_p),('lookup',ct.c_void_p),('mat',ct.c_void_p)]
    def __init__(self,capacity,d):
        self.keys=np.empty(capacity,np.uint64)
        self.head=np.zeros(2*capacity,np.int32)
        self.X=np.zeros((capacity,d))
        super().__init__(capacity,0,self.keys.ctypes.data,self.head.ctypes.data,self.X.ctypes.data)
    def diag(self,api):
        d=self.X.shape[1]
        gram=np.zeros((d,d))
        assert api.norm(ct.byref(self),gram.ctypes.data)==0
        return np.diag(gram).copy()
def execute(api,i,fields):
    G=sym[list(f.stab((i,)))]
    xyz=np.ascontiguousarray(f.ix@np.array([1,64,4096]),np.int32)
    p=-int(xyz[idx[i]])
    depth=fields[6][1].shape[1]
    assert api.start(depth,len(G),p,G.ctypes.data,xyz.ctypes.data,iv.ctypes.data)==0
    for d,(ids,X)in fields.items():
        assert X.dtype==np.float64 and ids.dtype==np.uint64 and X.flags.c_contiguous and ids.flags.c_contiguous
        assert X.shape==(len(ids),depth)
    size=json.loads((owner/'size.json').read_bytes())[f.abc[i]]['count'][6]
    if len(fields[6][0])>50:
        C=Table(2800000 if len(G)==4 else 1600000,depth)
        F=Table(size+1,depth)
    else:C=Table(10000,depth);F=Table(220000,depth)
    ids,X=fields[6]
    assert not api.erase(ct.byref(C),len(ids),ids.ctypes.data,X.ctypes.data)
    marks=ct.c_uint64()
    assert not api.restore(ct.byref(C),ct.byref(F),ct.byref(marks))
    events=[marks.value]
    surv=C.used;del C
    def insert(d):
        ids,X=fields[d]
        marks=ct.c_uint64()
        assert not api.post6(ct.byref(F),len(ids),d,ids.ctypes.data,X.ctypes.data,f.lin,ct.byref(marks))
        events.append(marks.value)
    raw=F.diag(api);insert(6)
    add=F.diag(api)
    insert(5);insert(4)
    combined=F.diag(api)
    print(f.abc[i],surv,F.used,events,float(raw.sum()),float(combined.sum()),flush=True)
    return dict(survivors=surv,rows=F.used,events=events,pair=raw.tolist(),add=add.tolist(),joint=combined.tolist())
def collect(w,five,s,cut):
    i=f.root['acd'.index(s)]
    H,G=kernels((i,),[s])
    codes=encode(np.asarray(H,np.uint64))
    A={4:(codes,np.ascontiguousarray(G[s][:,1:31][:,cut]))}
    with np.load(five/(s+'5.npz'))as g:A[5]=(g['ids'],np.ascontiguousarray(g['T'][:,cut]))
    ids,T,meta=read(w,s)
    A[6]=(ids,np.ascontiguousarray(T[:,cut]))
    return i,A
def run(w,five,sel):
    with middlelib()as api:
        for s in sel or 'ad':
            p=w/(s+'6middle.json')
            if p.exists():continue
            out=None
            for a in range(0,30,15):
                i,fields=collect(w,five,s,slice(a,a+15))
                r=execute(api,i,fields)
                if out is None:out=r
                else:
                    for k in ('pair','add','joint'):out[k]+=r[k]
                    for k in ('survivors','rows','events'):assert out[k]==r[k]
                del fields
            old=json.loads((dest/'checked.json').read_bytes())['rows'][s]['joint'][6]
            D,J,X=map(np.array,[out['add'],out['joint'],old])
            assert np.max(abs(J-D-X)-2*np.sqrt(D*X))<1e-10
            with p.open('x')as fp:json.dump(out,fp,separators=(',',':'))
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:])
