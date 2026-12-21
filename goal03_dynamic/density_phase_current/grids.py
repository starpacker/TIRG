"""Deterministic signed squares and incoming projection against the complete 144 band."""
from price7 import *
import hashlib,os,subprocess,ctypes as ct,tempfile,gzip
from contextlib import contextmanager
from math import isqrt,prod
G=1<<46
@contextmanager
def custom():
    with tempfile.TemporaryDirectory(prefix='tirg-hist-')as td:
        p=Path(td);lib=p/('grid.dll'if os.name=='nt'else'grid.so')
        zig=p.parent/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        subprocess.run(cc+['-O3','-shared','-fPIC',str(root/'grid.c'),'-o',str(lib)],cwd=td,check=True)
        a=ct.CDLL(str(lib));P=ct.c_void_p
        a.grid.argtypes=[ct.c_int]*2+[P]*6
        a.accumulate.argtypes=[ct.c_int]+[P]*4
        try:yield a
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(a._handle)
def integers(buf):
    return [int.from_bytes(buf.raw[i:i+16],'little',signed=True)for i in range(0,len(buf.raw),16)]
def freq(n,j):
    lam=F(1487*n+4500*j,500)
    d=lam-144
    return lam,d,d+bl.alpha*lam*(d>0)
def fixed(n,j):
    t,d,y=freq(n,j)
    z=isqrt((t*abs(d)*(1<<96)/y**2)//1)
    assert z<32*(1<<48)
    return z if d>0 else -z
def run_one(a,dest,n,tab,out):
    scalars=np.array([fixed(n,j)for j in range(n*9+1)],dtype='i8')
    total=ct.create_string_buffer(16*4*len(scalars))
    cursor=0;seen=0
    sha=hashlib.sha256()
    with (dest/f'rows{n}.bin').open('rb')as f:
        for blob in iter(lambda:f.read(72*65536),b''):
            sha.update(blob)
            words=np.frombuffer(blob,'>u8').reshape(-1,9)[:,0].copy()
            if n==7:words-=128
            assert np.all(words[:-1]<words[1:])
            m=len(words)
            seen+=m
            rates=np.frombuffer(blob,'i4').reshape(-1,18)[:,2].copy()
            V=np.frombuffer(blob,'d').reshape(-1,9)
            t=V[:,4].copy(); r=V[:,2].copy()
            y=np.empty(m,dtype='i8')
            rc=a.grid(m,n,rates.ctypes.data,t.ctypes.data,r.ctypes.data,scalars.ctypes.data,total,y.ctypes.data)
            assert rc==0,rc
            nxt=int(np.searchsorted(tab['f0'],words[-1],side='right'))
            slab=tab[cursor:nxt]
            pos=np.searchsorted(words,slab['f0'])
            assert np.array_equal(words[pos],slab['f0'])
            assert np.all((slab['f1']>0)==(rates[pos]<72000))
            col=slab['f1'].copy();x=slab['f2'].copy();l=y[pos]
            rc=a.accumulate(len(pos),col.ctypes.data,x.ctypes.data,l.ctypes.data,out)
            assert rc==0,rc
            cursor=nxt
    assert cursor==len(tab)
    assert seen=={7:2361188,8:31142228}[n]
    data=integers(total)
    return dict(hist=[data[j:j+4]for j in range(0,len(data),4)],sha256=sha.hexdigest(),size=len(tab),rows=seen)
def run(dest,space,limit=16000):
    with np.load(dest/'solution.npz')as src:
        x=src['c']
        assert x.shape==(177558,) and np.max(np.abs(x))<limit
        digest=hashlib.sha256(x.tobytes()).hexdigest()
    with custom()as a:
        rhs=ct.create_string_buffer(16*7959)
        stats={}
        for n in (7,8):
            tab=partition(space,n)
            print(n,len(tab),file=sys.stderr,flush=True)
            stats[str(n)]=run_one(a,dest,n,tab,rhs)
            del tab
        v=integers(rhs)
    # Store trial inverse and exact product to allow cheap replay; verify the latter with --matrix.
    u=s.propose(space,[[(i*s.P)//G for i in v]])[0]
    y=s.exact_mv(space,[u])[0]
    return dict(stats=stats,grid=G,x_sha256=digest,rhs=v,inverse=u,product=y)
if __name__=='__main__':
    path=root/'grids.json.gz'
    z=run(*map(Path,sys.argv[1:3]))
    if '--write'in sys.argv:
        with path.open('xb')as f:f.write(gzip.compress(json.dumps(z,separators=(',',':')).encode(),mtime=0))
    else:
        ref=json.loads(gzip.decompress(path.read_bytes()))
        for field in ('rhs','grid','x_sha256','stats'):assert ref[field]==z[field]
        assert s.exact_mv(Path(sys.argv[2]),[ref['inverse']])[0]==ref['product']
    print({n:(x['size'],x['rows'])for n,x in z['stats'].items()})
