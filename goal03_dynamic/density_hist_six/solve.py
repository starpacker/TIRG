"""Sixth homogeneous chaos, integer low-rank contraction and orbit folding."""
from pathlib import Path
import sys,gzip,struct
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_hist_control'))
from low import np,ct,os,contextmanager,tempfile,subprocess,inputs,M,product,permutations,time,F,prod,S,json
@contextmanager
def module(source='triple.c'):
    with tempfile.TemporaryDirectory(prefix='history-six-')as td:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        dst=Path(td)/('rank.dll'if os.name=='nt'else'rank.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(base/source),'-o',str(dst)],cwd=td,check=True)
        lib=ct.CDLL(str(dst))
        lib.setup.argtypes=[ct.c_void_p]*4
        lib.rank6.argtypes=[ct.c_void_p]*5
        lib.rank6.restype=lib.setup.restype=ct.c_int
        try:yield lib
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)
def setup(api):
    s=np.array([1024*a+32*b+c for a,b,c in M.K],dtype=np.int32)
    maps=[bytes(M.idx[tuple(sign[j]*z[p[j]]for j in range(3))] for z in M.K)
          for p in permutations(range(3))for sign in product((1,-1),repeat=3)]
    order=[0,1,6,7]+[v for v in range(48)if v not in (0,1,6,7)]
    group=b''.join(maps[v]for v in order)
    labels=np.empty((350000,6),dtype=np.uint8)
    count=np.zeros(350000,np.int32)
    n=api.setup(s.ctypes.data,group,labels.ctypes.data,count.ctypes.data)
    assert 0<n<350000
    return labels[:n],count[:n],group
def solve(api,n,data):
    a,b=data
    assert len(a)==len(b)==7
    assert all(np.array_equal(x[0],y[0])for x,y in zip(a,b))
    N=np.array([len(h)for h,x,r in a],np.int32)
    H=(ct.c_void_p*7)(*(h.ctypes.data for h,x,r in a))
    V,E=[(ct.c_void_p*14)(*(z[i].ctypes.data for z in a+b))for i in (1,2)]
    out=np.zeros((2,n,4),np.uint64)
    assert not api.rank6(N.ctypes.data,H,V,E,out.ctypes.data)
    return out
def pair(r):
    return int.from_bytes(r[:16],'little',signed=True),int.from_bytes(r[16:],'little')
def masses(labels,count,rows):
    # 48 is divisible by every orbit size.
    tot=0
    for w,n,r in zip(labels,count,rows):
        v,e=pair(r.tobytes())
        tot+=(abs(v)+e)**2*M.fact(bytes(w))*(48//int(n))
    return F(16*tot,48*S**4)
def work(api,labels,count,cam):
    begin=time.process_time()
    data=[list(inputs(cam,i))for i in (1,-1)]
    print(cam,'inputs',time.process_time()-begin,flush=True)
    out=solve(api,len(count),data)
    del data
    print(cam,'CPU',time.process_time()-begin,'masses',*[float(masses(labels,count,r))for r in out],flush=True)
    return out
def record(name,raw):
    path=base/(name+'.gz')
    if path.exists():assert gzip.decompress(path.read_bytes())==raw
    else:
        with path.open('xb')as f:f.write(gzip.compress(raw,compresslevel=4,mtime=0))
if __name__=='__main__':
    assert sys.byteorder=='little'
    with module()as api:
        labels,count,group=setup(api)
        record('orbit',labels.tobytes()+count.astype('u1').tobytes())
        for cam in 'AB':
            if '--only-B' in sys.argv and cam=='A':continue
            result=work(api,labels,count,cam)
            record(cam,result.tobytes())
