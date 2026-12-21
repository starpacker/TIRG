"""Joint two-unread transfer across both possible late time patterns."""
from pathlib import Path
import sys
pairhome=Path(__file__).resolve().parent
sys.path.insert(0,str(pairhome.parent/'density_lag_three_early'))
from single import *
@contextmanager
def engine():
    with tempfile.TemporaryDirectory(prefix='tirg-two-')as wd:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        dest=Path(wd)/('p.dll'if os.name=='nt'else'p.so')
        src=Path(wd)/'pair.c'
        src.write_bytes((here/'mark.c').read_bytes()+b'\n'+(pairhome/'fold.h').read_bytes())
        subprocess.run(cc+['-O3','-shared','-fPIC',str(src),'-o',str(dest)],cwd=wd,check=True)
        dll=ct.CDLL(str(dest))
        dll.mark.argtypes=[ct.c_int]*5+[ct.c_void_p]*9
        dll.fold.argtypes=[ct.c_int]*6+[ct.c_void_p]*5
        try:yield dll
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(dll._handle)
class Fold:
    def __init__(self,dll,E,ops,a,dim,cap):
        self.args=(np.array([idx[k]for k in a],np.uint8),sym[list(f.stab(E))],f.ix.astype(np.int32),iv,*spans_array(a,ops))
        self.dim=dim
        self.cap=cap
        self.look=np.zeros(2*cap,np.uint32)
        self.keys=np.zeros(cap,np.uint64)
        self.table=np.zeros((cap,dim))
        self.items=np.empty(1000000,rawrow)
        self.emitted=self.used=0
        self.dll=dll
    def put(self,H,X):
        assert X.shape==(len(H),self.dim) and X.flags.c_contiguous and H.flags.c_contiguous
        a=0;step=8000
        while a<len(H):
            b=min(len(H),a+step)
            n=self.dll.mark(b-a,5,len(self.args[0]),len(self.args[1]),len(self.items),
                      *(t.ctypes.data for t in (*self.args,H[a:b],self.items)))
            if n==-1:
                assert step>1
                step//=2
                continue
            assert n>=0,n
            self.used=self.dll.fold(n,5,b-a,self.dim,self.used,self.cap,
              *(t.ctypes.data for t in (self.items,X[a:b],self.look,self.keys,self.table)))
            assert self.used>=0,self.used
            self.emitted+=n
            a=b
    def get(self):
        return self.keys[:self.used],self.table[:self.used]
def paircode(E,A):
    return code(E)+'_'+code(A)
def before(E,A,N):
    # Group translation-equivalent true propagation by the unread pair.
    src=groups()[E]
    folder=base/code(E)
    vals=[(c,m,tuple(r))for c,m,r in json.loads((folder/'vals.json').read_bytes())]
    X,_=assign(E,src,vals,N)
    merged=defaultdict(lambda:np.zeros_like(next(iter(X.values()))))
    for (t,p,early),a in X.items():
        if any(tuple(b for b,r in act)==A for act,V,k,y in each(early,p)):
            merged[p,early]+=a
    if not merged:return
    B=np.vstack(list(merged.values())).T.copy()
    U,s,V=np.linalg.svd(B,full_matrices=False)
    r=min(len(s),int((s>s[0]*1e-15).sum()+2))
    L=np.ascontiguousarray(U[:,:r]*s[:r])
    R=V[:r]
    err=np.max(abs(L@R-B))/np.max(abs(B))
    assert err<2e-13
    times={t:R[:,i*N.n:(i+1)*N.n].T for i,t in enumerate(merged)}
    return L,times,float(err)
def parts(E,B):
    root=base/code(E)
    note=json.loads(paths(E)[1].read_bytes())
    for j in range(note['parts']):
        data=np.fromfile(root/(str(j)+'.raw'),dtype=rawrow)
        word=data['i']>>20
        starts=np.r_[0,np.flatnonzero(word[1:]!=word[:-1])+1]
        w,units=scaled(E,word[starts],np.ones(len(starts)))
        G=csr_matrix((data['v'],data['i']%2**20,np.r_[starts,len(word)]),shape=(len(starts),len(B)))
        del data,word
        yield w,np.ascontiguousarray((G@B)*units[:,None])
def project_pair(A,N,times,keys,M):
    names=keys>>2
    ids,pos=np.unique(names,return_inverse=True)
    deg,lam,wt=metrics(ids,A[0],A[1:])
    rates,bins=np.unique(lam,return_inverse=True)
    dest=defaultdict(lambda:np.zeros((len(rates),N.n,M.shape[1])))
    out={}
    for mask in sorted(set(map(int,keys%4))):
        dest.clear()
        hit=np.flatnonzero(keys%4==mask)
        for (p,early),T in times.items():
            for act,V,k,y in each(early,p):
                if tuple(b for b,t in act)!=A:continue
                W=weight(N,rates,mask,p,act,V,k,y)@T
                for j,(i,t)in enumerate(act):
                    if y is not None and t>y:continue
                    labels=tuple((b,0 if y is None else max(0,r-y))for b,r in act[:j]+act[j+1:])
                    dest[f.shape_name(i,labels,k).replace('/','-')]+=W
        for name,Q0 in dest.items():
            if name not in out:out[name]=np.zeros((len(ids),N.n))
            for j in range(0,len(hit),4000):
                ix=hit[j:j+4000]
                ri=pos[ix]
                out[name][ri]+=np.einsum('ntj,nj->nt',Q0[bins[ri]],M[ix])
    return ids,out
def compute(dll,ops,E,A,N,dest):
    case=before(E,A,N)
    if case is None:return
    B,times,err=case
    a=list(E)
    for i in A:a.remove(i)
    cap=1600000 if a else 920000
    T=Fold(dll,A,ops,a,B.shape[1],cap)
    for H,X in parts(E,B):T.put(H,X)
    print(paircode(E,A),T.emitted,T.used,B.shape,err,flush=True)
    ids,out=project_pair(A,N,times,*T.get())
    path=dest/(paircode(E,A)+'.npz')
    with path.open('xb')as stream:
        np.savez(stream,ids=ids,stats=[T.emitted,T.used,B.shape[1],err],**out)
def stage(dest,select=()):
    dest.mkdir(exist_ok=True)
    N=f.Nodes(10)
    ops=raw()
    with engine()as dll:
        for E in groups():
            for A in sorted(set(combinations(E,2))):
                if select and code(A)not in select:continue
                if (dest/(paircode(E,A)+'.npz')).exists():continue
                compute(dll,ops,E,A,N,dest)
if __name__=='__main__':stage(Path(sys.argv[1]),sys.argv[2:])
