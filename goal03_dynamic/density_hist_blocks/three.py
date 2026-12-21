"""Triples restricted to parity classes on all unmatched slots. Check pooled receipts."""
from block import *
left={}
for g in range(48):
    if g not in left:
        i=len(set(left.values()))
        for h in range(4):left[multiply(h,g)]=i
labels=bytes(min(g for g in range(48)if left[g]==i)for i in range(12))
comp=bytes(multiply(a,b)for a,b in product(range(48),repeat=2))
@contextmanager
def triple():
    with tempfile.TemporaryDirectory(prefix='hist-block3-')as td:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        dst=Path(td)/('triples.dll'if os.name=='nt'else'triples.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(here0/'three.c'),'-o',str(dst)],cwd=td,check=True)
        lib=ct.CDLL(str(dst));p=ct.c_void_p;i=ct.c_int
        lib.init3.argtypes=[p]*4;lib.init3.restype=None
        lib.make3.argtypes=[i,i,p,p];lib.make3.restype=None
        lib.table3out.argtypes=[p,p];lib.table3out.restype=None
        lib.done3.restype=None
        try:
            mom=np.array([1024*a+32*b+c for a,b,c in M.K],np.int32)
            tags=np.array([P(*k)for k in M.K],np.int32)
            lib.init3(mom.ctypes.data,tr,tags.ctypes.data,labels)
            yield lib
        finally:
            lib.done3()
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)
def by_angle(w,g):
    w=w.reshape((8,12,18,12,18))
    tab=np.zeros((8,18,18),object)
    for i in range(48):
        j=multiply(g,i)
        for z in range(8):
            tab[permute(i,z)]+=w[z,left[i],:,left[j],:]
    assert not (tab%96).any()
    return tab//96
def verify3(c,w):
    for a,b in product(range(3,7),repeat=2):
        f=lambda d:slice(*{3:(0,1),4:(1,2),5:(2,10),6:(10,18)}[d])
        den=fac(a)*fac(b)*comb(a,3)*comb(b,3)*max(1,a-3)*max(1,b-3)*M.ff**4
        value=sum(w[g][:,f(a),f(b)].sum()for g in range(48))
        assert F(value,den*48)==c(a,b,3),(a,b,float(F(value,den*48)),float(c(a,b,3)))
def run3(api,cam,tags):
    for tag in tags:
        start=time.process_time()
        sign=1 if tag=='plus'else -1
        layers=t.layers(cam,sign,'all',F(17 if sign==1 else 23,40))
        old=json.loads(gzip.decompress((here/(cam+'_'+tag+'.gz')).read_bytes()))
        for d in reversed(range(3,7 if tag==tags[0]else 6)):
            h,v,e=M.arrays(sum((x.get(d,[])for x in layers),[]),d)
            del e
            assert old['trace'][str(d)]==sumgrid(h,v,d) and 0<=v.min()<=v.max()<1<<24
            v=v.astype(np.uint32)
            api.make3(d,len(h),h.ctypes.data,v.ctypes.data)
            del h,v
        print(cam,tag,'prepared',time.process_time()-start,flush=True)
        dst=np.zeros((8,216,216,2),np.uint64)
        api.table3out(comp,dst.ctypes.data)
        w=integers(dst)
        print(cam,tag,'dotted',time.process_time()-start,flush=True)
        t0={g:by_angle(w,g)for g in sorted(set(orientations().values()))}
        c=G['contractions'](here/(cam+'_'+tag+'.gz'),cam,tag,True)
        verify3(c,{g:t0[orientations()[g]]for g in range(48)})
        data=json.dumps({g:q.tolist()for g,q in t0.items()},separators=(',',':')).encode()
        p=here0/f'{cam}_{tag}3.gz'
        if p.exists():assert gzip.decompress(p.read_bytes())==data
        else:
            with p.open('xb')as f:f.write(gzip.compress(data,mtime=0))
        print(cam,tag,'verified',time.process_time()-start,flush=True)
if __name__=='__main__':
    with triple()as api:
        for cam in 'AB':
            if len(sys.argv)==1 or cam in sys.argv:
                run3(api,cam,[k for k in ('minus','plus')if k in sys.argv]or ['minus','plus'])
