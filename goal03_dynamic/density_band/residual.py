"""Independent __int128 residual, directly against the lower triangle."""
from product import *
sys.path.insert(0,str(path.parent/'density_factor'))
import factor as fp
def audit(w):
    m=json.loads((w/'head.json').read_bytes())
    n=m['n']
    G=np.memmap(w/'mat',dtype='<i8',shape=(n,n),mode='r')
    got=json.loads((w/'result.json').read_bytes())
    assert hashlib.sha256(G).hexdigest()==got['matrix_sha256']
    lib=w/('residual.dll' if os.name=='nt' else 'residual.so')
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cc=[str(zig),'cc'] if zig.exists() else [os.getenv('CC','cc')]
    subprocess.run(cc+['-O3','-fPIC','-shared',str(path/'residual.c'),'-o',str(lib)],cwd=w,check=True)
    fn=ct.CDLL(str(lib)).audit
    fn.argtypes=ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p
    fn.restype=ct.c_int
    rows=np.zeros(n,dtype='<i8')
    a=np.zeros((n,n),dtype='f8')
    with fp.threadpool_limits(limits=1,user_api='blas'):
        peak=fp._proposal(G,a,12,192)
    assert peak<1024
    l=np.rint(a*2**35).astype('<i8')
    del a
    assert fn(n,G.ctypes.data,l.ctypes.data,rows.ctypes.data)==1
    result=dict(matrix_sha256=got['matrix_sha256'],bits=35,shift=12,
              triangular_entries=n*(n+1)//2,products=n*(n+1)*(n+2)//6,
              row_max=int(max(rows)),limit=2**58,denominator=2**70)
    assert result['row_max']<result['limit']
    return result
if __name__=='__main__':print(json.dumps(audit(Path(sys.argv[1])),indent=1))
