from block import *
@contextmanager
def quad():
    with tempfile.TemporaryDirectory(prefix='hist-block4-')as td:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        dst=Path(td)/('quad.dll'if os.name=='nt'else'quad.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(here0/'four.c'),'-o',str(dst)],cwd=td,check=True)
        lib=ct.CDLL(str(dst));p=ct.c_void_p;i=ct.c_int
        lib.prepare4.argtypes=[p]*2;lib.prepare4.restype=None
        lib.batch.argtypes=[p,p,p,i,p,p,p];lib.batch.restype=None
        lib.track.argtypes=[p,p];lib.track.restype=None
        try:
            mom=np.array([1024*a+32*b+c for a,b,c in M.K],np.int32)
            lib.prepare4(mom.ctypes.data,tr)
            yield lib
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)
def extract(api,data,g):
    H,V=zip(*(data[d]for d in (4,5,6)))
    assert all(h.dtype==np.uint8 and v.dtype==np.uint32 and h.flags.c_contiguous and v.flags.c_contiguous and len(h)==len(v)for h,v in zip(H,V))
    p=(ct.c_void_p*3)
    dst=np.zeros((3,7,7,2),np.uint64)
    api.batch((ct.c_int*3)(*map(len,H)),p(*(h.ctypes.data for h in H)),p(*(v.ctypes.data for v in V)),
              1,bytes([g]),bytes([inverse(g)]),dst.ctypes.data)
    tags=np.array([P(*k)for k in M.K],np.int32)
    out=np.zeros((3,9,9,8,8,8,2),np.uint64)
    api.track(tags.ctypes.data,out.ctypes.data)
    return out
def run4(api,cam,tags):
    items={}
    for tag in tags:
        start=time.process_time()
        sign=1 if tag=='plus'else -1
        layers=t.layers(cam,sign,'all',F(17 if sign==1 else 23,40))
        old=json.loads(gzip.decompress((here/(cam+'_'+tag+'.gz')).read_bytes()))
        for d in reversed(range(4,7 if tag==tags[0]else 6)):
            h,v,e=M.arrays(sum((x.get(d,[])for x in layers),[]),d)
            del e
            assert old['trace'][str(d)]==sumgrid(h,v,d) and 0<=v.min()<=v.max()<1<<24
            items[d]=(h,v.astype(np.uint32))
            del h,v
        print(cam,tag,'prepared',time.process_time()-start,flush=True)
        c=G['contractions'](here/(cam+'_'+tag+'.gz'),cam,tag,True)
        data={}
        for g in sorted(set(orientations().values())):
            dst=extract(api,items,g)
            check=integers(dst).sum(axis=(3,4,5))
            for r in range(4,7):
                for a,b in product(range(r,7),repeat=2):
                    for i,j in product(range(a-r+1),range(b-r+1)):
                        den=fac(a)*fac(b)*comb(a,r)*comb(b,r)*comb(a-r,i)*comb(b-r,j)*M.ff**4
                        assert F(check[r-4,3*(a-r)+i,3*(b-r)+j],den)==c(a,b,r)[g]
            data[f'g{g}']=dst
            print(cam,tag,'orientation',g,time.process_time()-start,flush=True)
        p=here0/f'{cam}_{tag}4.npz'
        if p.exists():
            with np.load(p)as f:assert all(np.array_equal(f[k],v)for k,v in data.items())
        else:np.savez_compressed(p,**data)
if __name__=='__main__':
    with quad()as api:
        for cam in 'AB':
            if len(sys.argv)==1 or cam in sys.argv:
                run4(api,cam,[k for k in ('minus','plus')if k in sys.argv]or ['minus','plus'])
