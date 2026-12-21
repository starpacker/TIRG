"""Exact four-, five- and six-slot squared contractions via the lower-dimensional side."""
from grams import *
from functools import cache
from collections import defaultdict
from itertools import product
@cache
def multiply(a,b):return maps.index(bytes(maps[a][i]for i in maps[b]))
def inverse(g):return next(i for i in range(48)if multiply(g,i)==0)
@cache
def reps():
    tab={}
    for g in range(48):
        if g in tab:continue
        for rev in (0,1):
            for x,y in product(range(4),repeat=2):
                k=multiply(multiply(x,inverse(g)if rev else g),y)
                if k not in tab:tab[k]=(g,rev)
                else:assert tab[k][0]==g
    assert len(tab)==48
    return tab
@contextmanager
def native4():
    with tempfile.TemporaryDirectory(prefix='hist-gram-')as td:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        dst=Path(td)/('outer.dll'if os.name=='nt'else'outer.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(here/'outer.c'),'-o',str(dst)],cwd=td,check=True)
        lib=ct.CDLL(str(dst))
        ptr=ct.c_void_p
        lib.prepare4.argtypes=[ptr,ptr]
        lib.prepare4.restype=None
        lib.batch.argtypes=[ptr,ptr,ptr,ct.c_int,ptr,ptr,ptr]
        lib.batch.restype=None
        try:
            mom=np.array([1024*a+32*b+c for a,b,c in M.K],np.int32)
            lib.prepare4(mom.ctypes.data,tr)
            yield lib
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)
def table4(api,data):
    keys=bytes(sorted({g for g,t in reps().values()}))
    inv=bytes(map(inverse,keys))
    H,V=zip(*(data[d]for d in (4,5,6)))
    assert all(h.dtype==np.uint8 and v.dtype==np.uint32 and h.flags.c_contiguous and v.flags.c_contiguous and len(h)==len(v)for h,v in zip(H,V))
    p=(ct.c_void_p*3)
    dst=np.zeros((len(keys),3,7,7,2),np.uint64)
    api.batch((ct.c_int*3)(*map(len,H)),p(*(h.ctypes.data for h in H)),p(*(v.ctypes.data for v in V)),
              len(keys),keys,inv,dst.ctypes.data)
    a=np.array([int(x)+(int(y)<<64)for x,y in dst.reshape(-1,2)],dtype=object).reshape(dst.shape[:-1])
    return [a[keys.index(g)].transpose(0,2,1).tolist() if rev else a[keys.index(g)].tolist()
            for g,rev in map(reps().get,range(48))]
def gen(cam,api):
    data={}
    for sign,tag in [(1,'plus'),(-1,'minus')]:
        t0=time.process_time()
        layers=t.layers(cam,sign,'all',F(17 if sign==1 else 23,40))
        old=json.loads(gzip.decompress((here/(cam+'_'+tag+'.gz')).read_bytes()))
        for d in reversed(range(4,7 if sign==1 else 6)):
            h,v,z=M.arrays(sum((x.get(d,[])for x in layers),[]),d)
            del z
            assert old['trace'][str(d)]==sumgrid(h,v,d) and 0<=v.min()<=v.max()<1<<24
            data[d]=(h,v.astype(np.uint32))
            del h,v
        print(cam,tag,'prepared',time.process_time()-t0,flush=True)
        vals=table4(api,data)
        for g,row in enumerate(vals):
            for r in range(4,7):
                for a,b in product(range(r,7),repeat=2):
                    assert vals[inverse(g)][r-4][b][a]==row[r-4][a][b]
            for d in range(4,7):
                assert row[d-4][d][d]<=old['trace'][str(d)][0]**2
                if g==0:assert row[d-4][d][d]==old['trace'][str(d)][0]**2
        for r in range(4,7):
            for d in range(r,7):
                w=vals[0][r-4][d][d]
                if d-r==2:assert w==old['cross'][0][d][d]
                if d-r==1:assert w==sum(x*x for x in old['trace'][str(d)][1])
        payload=json.dumps(vals,separators=(',',':')).encode()
        p=here/(cam+'_r4_'+tag+'.gz')
        if p.exists():assert gzip.decompress(p.read_bytes())==payload
        else:
            with p.open('xb')as f:f.write(gzip.compress(payload,mtime=0))
        print(cam,tag,'complete',time.process_time()-t0,flush=True)
if __name__=='__main__':
    with native4()as api:
        for cam in 'AB':
            if len(sys.argv)==1 or cam in sys.argv[1:]:gen(cam,api)
