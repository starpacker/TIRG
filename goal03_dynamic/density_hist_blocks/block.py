"""Parity constraints on a common four-vertex graph. Integer pilot."""
import sys,runpy,time,json,tempfile
from pathlib import Path
here0=Path(__file__).resolve().parent
sys.path.insert(0,str(here0.parent/'density_hist_gram'))
from outer import *
G=runpy.run_path(str(here/'check.py'))
def P(a,b,c):return (a%2)*4+(b%2)*2+c%2
def permute(g,u):
    t,s=group[g]
    v=(u//4,(u//2)%2,u%2)
    return P(*(v[i]for i in t))
cols={r:[(d,e)for d in range(2,7)for e in range((d-r)//2+1)]for r in range(3)}
@cache
def orientations():
    table={}
    for g in range(48):
        if g not in table:
            for i,j in product(range(4),repeat=2):
                k=multiply(multiply(i,g),j)
                if k in table:assert g==table[k]
                table[k]=g
    return table
@contextmanager
def block():
    with tempfile.TemporaryDirectory(prefix='hist-block-')as td:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        dst=Path(td)/('block.dll'if os.name=='nt'else'block.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(here0/'block.c'),'-o',str(dst)],cwd=td,check=True)
        lib=ct.CDLL(str(dst))
        p=ct.c_void_p;i=ct.c_int
        lib.init.argtypes=[p]*3;lib.init.restype=None
        lib.make.argtypes=[i,i,p,p];lib.make.restype=None
        lib.table2.argtypes=[i]*3+[p]*4;lib.table2.restype=None
        lib.done.restype=None
        try:
            mom=np.array([1024*a+32*b+c for a,b,c in M.K],np.int32)
            tags=np.array([P(*k)for k in M.K],np.int32)
            lib.init(mom.ctypes.data,tr,tags.ctypes.data)
            yield lib
        finally:
            lib.done()
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)
def harvest(api,g,r):
    ds,es=zip(*cols[r]);n=len(ds)
    back=bytes(permute(inverse(g),u)for u in range(8))
    dst=np.zeros((n,n,8,8,8,2),np.uint64)
    api.table2(g,r,n,bytes(ds),bytes(es),back,dst.ctypes.data)
    return dst
def integers(dst):
    return (dst[...,0].astype(object)+(dst[...,1].astype(object)<<64))
def verify(c,g,r,dst):
    xx=integers(dst).sum(axis=(2,3,4))
    for i,(d,e)in enumerate(cols[r]):
        for j,(a,b)in enumerate(cols[r]):
            den=fac(d)*fac(a)*comb(d,r)*comb(a,r)*comb(d-r,e)*comb(a-r,b)*M.ff**4
            assert F(xx[i,j],den)==c(d,a,r)[g],(g,r,d,e,a,b,xx[i,j],float(c(d,a,r)[g]))
def run(api,cam,tags):
    for tag in tags:
        t0=time.process_time()
        sign=1 if tag=='plus'else -1
        layers=t.layers(cam,sign,'all',F(17 if sign==1 else 23,40))
        old=json.loads(gzip.decompress((here/(cam+'_'+tag+'.gz')).read_bytes()))
        for d in reversed(range(2,7 if tag==tags[0]else 6)):
            h,v,e=M.arrays(sum((x.get(d,[])for x in layers),[]),d)
            del e
            assert old['trace'][str(d)]==sumgrid(h,v,d) and 0<=v.min()<=v.max()<1<<24
            v=v.astype(np.uint32)
            api.make(d,len(h),h.ctypes.data,v.ctypes.data)
            del h,v
            print(cam,tag,'degree',d,time.process_time()-t0,flush=True)
        data={}
        c=G['contractions'](here/(cam+'_'+tag+'.gz'),cam,tag,True)
        for g in sorted(set(orientations().values())):
            for r in range(3):
                dst=harvest(api,g,r)
                verify(c,g,r,dst)
                data[f'a{g}_{r}']=dst
            print(cam,tag,'orientation',g,time.process_time()-t0,flush=True)
        p=here0/f'{cam}_{tag}.npz'
        if p.exists():
            with np.load(p)as f:assert all(np.array_equal(f[k],v)for k,v in data.items())
        else:np.savez_compressed(p,**data)
if __name__=='__main__':
    with block()as api:
        for cam in 'AB':
            if len(sys.argv)==1 or cam in sys.argv:
                run(api,cam,[k for k in ('minus','plus')if k in sys.argv]or ['minus','plus'])
