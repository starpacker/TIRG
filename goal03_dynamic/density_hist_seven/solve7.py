"""Complete seventh-order signed contraction. Retain exact upper masses in each OU bin."""
from pathlib import Path
import sys,hashlib
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_hist_six'))
from solve import np,ct,os,contextmanager,tempfile,subprocess,inputs,M,product,permutations,time,F,prod,S,json
@contextmanager
def module():
    with tempfile.TemporaryDirectory(prefix='history-seven-')as td:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        dst=Path(td)/('rank.dll'if os.name=='nt'else'rank.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(base/'rank7.c'),'-o',str(dst)],cwd=td,check=True)
        lib=ct.CDLL(str(dst))
        for name,n in [('prepare',2),('rank7',5),('measure',4)]:
            f=getattr(lib,name);f.argtypes=[ct.c_void_p]*n
            f.restype=ct.c_int
        try:yield lib
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)
def setup(api):
    s=np.array([1024*a+32*b+c for a,b,c in M.K],dtype=np.int32)
    maps=[bytes(M.idx[tuple(sign[j]*z[p[j]] for j in range(3))] for z in M.K)
          for p in permutations(range(3))for sign in product((1,-1),repeat=3)]
    order=[0,1,6,7]+[v for v in range(48)if v not in (0,1,6,7)]
    group=b''.join(maps[v]for v in order)
    n=api.prepare(s.ctypes.data,group)
    return n,group
def solve7(api,n,data):
    a,b=data
    assert len(a)==len(b)==7
    assert all(np.array_equal(x[0],y[0])for x,y in zip(a,b))
    N=np.array([len(h)for h,x,r in a],np.int32)
    H=(ct.c_void_p*7)(*(h.ctypes.data for h,x,r in a))
    V,E=[(ct.c_void_p*14)(*(z[i].ctypes.data for z in a+b))for i in (1,2)]
    out=np.zeros((2,n,4),np.uint64)
    assert not api.rank7(N.ctypes.data,H,V,E,out.ctypes.data)
    labels=np.empty((n,7),np.uint8);counts=np.empty(n,np.uint8)
    totals=np.zeros((2,64,2),np.uint64)
    assert api.measure(out.ctypes.data,labels.ctypes.data,counts.ctypes.data,totals.ctypes.data)==n
    return labels,counts,out,totals
def record(name,data):
    path=base/(name+'.json')
    if path.exists():assert json.loads(path.read_bytes())==data
    else:
        with path.open('x')as f:json.dump(data,f,indent=1);f.write('\n')
def work(api,n,cam):
    start=time.process_time()
    data=[list(inputs(cam,i))for i in (1,-1)]
    print(cam,'input',time.process_time()-start,flush=True)
    labels,counts,out,g=solve7(api,n,data)
    del data
    print(cam,'CPU',time.process_time()-start,flush=True)
    assert int(counts.sum())==112032328
    result=dict(words=112032328,orbits=n,labels=hashlib.sha256(labels).hexdigest())
    for j,key in enumerate(('plus','minus')):
        v=[int(a)+(int(b)<<64)for a,b in g[j]]
        assert all(v[i]==0 for i in range(1,64,2))
        m=F(sum(v),3*S**4)
        print(cam,key,float(m),flush=True)
        result[key]=dict(mass=str(m),nums=v[::2],hash=hashlib.sha256(out[j]).hexdigest())
    record(cam,result)
if __name__=='__main__':
    assert sys.byteorder=='little'
    with module()as lib:
        n,group=setup(lib)
        for cam in 'AB':
            if len(sys.argv)>1 and cam not in sys.argv[1:]:continue
            work(lib,n,cam)
        lib.done7()
