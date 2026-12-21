"""Certified lower matrix on the 2^-40 grid."""
from assemble import *
import ctypes as ct,os,subprocess
def compile_at(tmp):
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    lib=tmp/('outer.dll' if os.name=='nt' else 'outer.so')
    cc=[str(zig),'cc'] if zig.exists() else [os.getenv('CC','cc')]
    subprocess.run(cc+['-O3','-fPIC','-shared',str(path/'product.c'),'-o',str(lib)],cwd=tmp,check=True)
    api=ct.CDLL(str(lib))
    a,p=ct.c_int64,ct.c_void_p
    api.accumulate.argtypes=a,p,p,a
    api.accumulate.restype=a
    api.finalize.argtypes=a,p,a,p
    api.finalize.restype=ct.c_int
    return api
def gram(work,meta):
    assert sys.byteorder=='little' and meta['grid']==grid==2**40
    api=compile_at(work)
    t,n,s=meta['entries'],meta['n'],meta['norm2']
    assert s<2**125 and n<30000
    # If F is the grid matrix in integer units and E its error, ||E||_F<=sqrt(t).
    fee=(2*(isqrt(t*s)+1)+t+grid-1)//grid+n
    h=np.zeros((n*(n+1)//2,2),dtype=np.int64)
    assert h.ctypes.data%16==0
    rows=count=0
    for i in range(bins):
        dat=np.fromfile(work/f'p{i}',dtype='V32')
        assert dat.ctypes.data%8==0
        size=api.accumulate(n,h.ctypes.data,dat.ctypes.data,len(dat))
        assert size>=0
        count+=len(dat)
        rows+=size
    assert count==t
    m=np.memmap(work/'mat',dtype='<i8',shape=(n,n),mode='w+')
    assert api.finalize(n,h.ctypes.data,fee,m.ctypes.data)==1
    m.flush()
    return m,dict(charge=fee,orbits=rows,diagonal=[int(m.diagonal().min()),int(m.diagonal().max())],
                  matrix_sha256=hashlib.sha256(m).hexdigest())
if __name__=='__main__':
    work=Path(sys.argv[1])
    meta=json.loads((work/'head.json').read_bytes())
    M,x=gram(work,meta)
    print(x,flush=True)
    (work/'result.json').write_text(json.dumps(x),encoding='ascii')
    if '--pilot' in sys.argv:
        import scipy.linalg as la
        a=np.asarray(M.T,dtype=np.float64)/grid
        for shift in (12,18,30):
            l,p=la.lapack.dpotrf(a-(2.**-shift)*np.eye(len(a)),lower=0,clean=0)
            print(shift,p,l.diagonal().min(),flush=True)
            if not p:break
