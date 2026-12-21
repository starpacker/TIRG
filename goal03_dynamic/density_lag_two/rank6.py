"""Dense rank-six projection from actual pre-D3 time columns. Keep signed contact terms."""
from rough import *
@contextmanager
def sixlib():
    with tempfile.TemporaryDirectory(prefix='tirg-six-')as wd:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        dest=Path(wd)/('p.dll'if os.name=='nt'else'p.so')
        src=Path(wd)/'pair.c'
        code=(here/'mark.c').read_text('utf8').replace('if(n-r>top)return 1;','if(n-r>top||n+r<top)return 1;')
        src.write_bytes(code.encode()+b'\n'+(pairhome/'fold.h').read_bytes())
        subprocess.run(cc+['-O3','-shared','-fPIC',str(src),'-o',str(dest)],cwd=wd,check=True)
        dll=ct.CDLL(str(dest))
        dll.mark.argtypes=[ct.c_int]*5+[ct.c_void_p]*9
        dll.fold.argtypes=[ct.c_int]*6+[ct.c_void_p]*5
        try:yield dll
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(dll._handle)
class SixFold(Fold):
    def put(self,H,X):
        assert X.shape==(len(H),self.dim) and X.flags.c_contiguous and H.flags.c_contiguous
        a=0;step=8000
        while a<len(H):
            b=min(len(H),a+step)
            n=self.dll.mark(b-a,6,len(self.args[0]),len(self.args[1]),len(self.items),
                      *(t.ctypes.data for t in (*self.args,H[a:b],self.items)))
            if n==-1:
                assert step>1
                step//=2
                continue
            assert n>=0,n
            self.used=self.dll.fold(n,6,b-a,self.dim,self.used,self.cap,
              *(t.ctypes.data for t in (self.items,X[a:b],self.look,self.keys,self.table)))
            assert self.used>=0,self.used
            self.emitted+=n
            a=b
def sixstage(dll,ops,E,A,dest):
    tag=paircode(E,A)
    saved=dest/('r6_'+tag+'.npz')
    if saved.exists():return
    z,D=weights2(E,A,f.Nodes(10))
    v=list(E)
    for i in A:v.remove(i)
    # The two simultaneous frames have one distinct measured lag; 12 directions are enough for a screen.
    r=min(12,D.shape[1])
    cap=6800000 if not v else 8300000
    T=SixFold(dll,A,ops,v,r,cap)
    for H,X in parts(E,np.ascontiguousarray(D[:,:r])):T.put(H,X)
    ids,table=T.get()
    eta=float(np.linalg.norm(z['S'][r:])/np.linalg.norm(z['S']))
    print(tag,T.emitted,T.used,r,eta,flush=True)
    with saved.open('xb')as stream:
        np.savez(stream,ids=ids,table=table,labels=z['labels'],loss=eta,L=z['L'][:,:54,:,:r],count=T.emitted)
def run6(dest,chosen):
    ops=raw()
    with sixlib()as dll:
        for name in chosen or ['dc','ac','dd','da']:
            A=next(x for x in groups()if code(x)==name)
            for E in family(A):sixstage(dll,ops,E,A,dest)
if __name__=='__main__':run6(Path(sys.argv[1]),sys.argv[2:])
