"""Check the large factor by direct __int128 summation in a mapped file."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_band'))
from residual import *
import tempfile
def run(w):
    m=json.loads((w/'head.json').read_bytes())
    n=m['n']
    assert n==7959 and m['R']==144 and F(m['C'])==F('1.02')
    G=np.memmap(w/'mat',dtype='<i8',shape=(n,n),mode='r')
    got=json.loads((w/'result.json').read_bytes())
    assert hashlib.sha256(G).hexdigest()==got['matrix_sha256']
    lib=w/('verify144.dll' if os.name=='nt' else 'verify144.so')
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cc=[str(zig),'cc'] if zig.exists() else [os.getenv('CC','cc')]
    subprocess.run(cc+['-O3','-fPIC','-shared',str(path/'residual.c'),'-o',str(lib)],cwd=w,check=True)
    fn=ct.CDLL(str(lib)).audit
    fn.argtypes=ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p
    fn.restype=ct.c_int
    rows=np.zeros(n,dtype='<i8')
    with tempfile.TemporaryFile(dir=w) as buf:
        buf.truncate(n*n*8)
        a=np.memmap(buf,dtype='<f8',shape=(n,n),mode='r+')
        with fp.threadpool_limits(limits=1,user_api='blas'):
            peak=fp._proposal(G,a,12,192)
        assert peak<1024
        l=a.view('<i8')
        for p in range(0,n,64):
            q=min(n,p+64)
            l[p:q]=np.rint(a[p:q]*2**35).astype('<i8')
        assert fn(n,G.ctypes.data,l.ctypes.data,rows.ctypes.data)==1
        del l,a
    return dict(matrix_sha256=got['matrix_sha256'],bits=35,shift=12,
              triangular_entries=n*(n+1)//2,products=n*(n+1)*(n+2)//6,
              row_max=int(max(rows)),limit=2**58,denominator=2**70)
if __name__=='__main__':print(json.dumps(run(Path(sys.argv[1])),indent=1))
