"""Certified negative four-products on two matched slots."""
from classes import *
sys.path.insert(0,str(base.parent/'density_hist_control'))
import low
assert low.S==10*M.ff
@contextmanager
def sign2():
    with tempfile.TemporaryDirectory(prefix='hist-sign-')as td:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        dst=Path(td)/('sign.dll'if os.name=='nt'else'sign.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(base/'signed.c'),'-o',str(dst)],cwd=td,check=True)
        lib=ct.CDLL(str(dst));p=ct.c_void_p;i=ct.c_int
        lib.init.argtypes=[p]*3;lib.init.restype=None
        lib.low2.argtypes=[i,i,p,p,p,p];lib.low2.restype=None
        lib.diff2.argtypes=[i,i,p,p,p,p];lib.diff2.restype=None
        lib.dispose.restype=None
        try:
            mom=np.array([1024*a+32*b+c for a,b,c in M.K],np.int32)
            tags=np.array([P(*k)for k in M.K],np.int32)
            lib.init(mom.ctypes.data,tr,tags.ctypes.data)
            yield lib
        finally:
            lib.dispose()
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)
def difference(api,g):
    ds,es=zip(*cols[2]);n=len(ds)
    back=bytes(permute(inverse(g),u)for u in range(8))
    dst=np.zeros((n,n,8,8,8,2),np.uint64)
    api.diff2(g,n,bytes(ds),bytes(es),back,dst.ctypes.data)
    return dst
def run2(api,cam):
    for sign,tag in [(-1,'minus'),(1,'plus')]:
        start=time.process_time()
        if sign==-1:
            layers=t.layers(cam,sign,'all',F(23,40))
            h,v,b=M.arrays(sum((x.get(6,[])for x in layers),[]),6)
            assert 0<=b.min()<=b.max()<(1<<24)
            b=b.astype(np.uint32)
            api.low2(6,len(h),h.ctypes.data,b.ctypes.data,None,None)
            del h,v,b,layers
            print(cam,'sixth',time.process_time()-start,flush=True)
        for d,(h,v,w) in zip(range(6),low.inputs(cam,sign)):
            if d<2:continue
            a=np.maximum(v-w,0)//10;b=np.maximum(-v-w,0)//10
            a=a.astype(np.uint32);b=b.astype(np.uint32);x=a+b
            assert not (a*b).any()
            api.low2(d,len(h),h.ctypes.data,x.ctypes.data,a.ctypes.data,b.ctypes.data)
        print(cam,tag,'layers',time.process_time()-start,flush=True)
        old=np.load(here0/f'{cam}_{tag}.npz')
        data={}
        for g in sorted(set(orientations().values())):
            u=difference(api,g)
            assert (2*integers(u)<=integers(old[f'a{g}_2'])).all()
            data[f'd{g}']=u
        p=base/f'{cam}_{tag}.npz'
        if p.exists():
            with np.load(p)as f:assert all(np.array_equal(f[k],v)for k,v in data.items())
        else:np.savez_compressed(p,**data)
        print(cam,tag,'checked',time.process_time()-start,flush=True)
if __name__=='__main__':
    with sign2()as api:
        for cam in 'AB':
            if len(sys.argv)==1 or cam in sys.argv:run2(api,cam)
