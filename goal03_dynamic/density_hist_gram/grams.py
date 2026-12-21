"""Emit two- and three-edge contraction certificates for the positive Wick envelope."""
from pathlib import Path
import sys,time,os,ctypes as ct,subprocess,tempfile,json,gzip
from fractions import Fraction as F
from math import factorial as fac,comb
from contextlib import contextmanager
from itertools import permutations,product
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_history_center'))
import center as t
M=t.M
np=M.np
group=[(p,s)for p in permutations(range(3))for s in product((1,-1),repeat=3)]
group=[group[i]for i in [0,1,6,7]+[j for j in range(48)if j not in (0,1,6,7)]]
maps=[bytes(M.idx[tuple(s[j]*z[p[j]]for j in range(3))]for z in M.K)for p,s in group]
tr=b''.join(maps)
def transform(p,i):
    perm,s=group[i]
    k=(p+16)%32-16
    j=((p-k)//32+16)%32-16
    w=((p-k-j*32)//1024,j,k)
    assert max(map(abs,w))<=9
    return sum(d*a*w[b]for d,a,b in zip((1024,32,1),s,perm))
@contextmanager
def native():
    with tempfile.TemporaryDirectory(prefix='hist-gram-')as td:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        dst=Path(td)/('gram.dll'if os.name=='nt'else'gram.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(here/'gram.c'),'-o',str(dst)],cwd=td,check=True)
        lib=ct.CDLL(str(dst))
        lib.update.argtypes=[ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p]
        lib.prepare.argtypes=[ct.c_void_p]*2
        lib.output_table.argtypes=[ct.c_void_p]*3
        lib.release.restype=None
        try:
            mom=np.array([1024*a+32*b+c for a,b,c in M.K],np.int32)
            n=lib.prepare(mom.ctypes.data,tr)
            print('canonical rows',n,flush=True)
            yield lib
        finally:
            lib.release()
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)
def sumgrid(H,V,d):
    # Trace and B1 numerators, original units 1/M.ff^2.
    v=V.astype(np.int64)
    w=np.ones(len(H),np.int64);n=w.copy()
    for i in range(1,d):n=1+n*(H[:,i]==H[:,i-1]);w*=n
    assert int(v.max())**2*int(w.max())<2**63
    x=w*v**2
    t=(2**63-1)//max(1,int(x.max()))
    y=sum(int(x[i:i+t].sum())for i in range(0,len(H),t))
    assert y*max(1,d)<2**63
    z=np.zeros(123,np.int64)
    for j in range(d):np.add.at(z,H[:,j],x)
    assert int(z.sum())==d*y
    return [y,z.tolist()]
def emit(lib):
    items=[np.zeros(s+(2,),np.uint64)for s in ((48,7,7),(7,22001),(7,7))]
    assert not lib.output_table(*(x.ctypes.data for x in items))
    def ints(a):return np.array([int(x)+(int(y)<<64)for x,y in a.reshape(-1,2)],dtype=object).reshape(a.shape[:-1])
    cross,b,pool=map(ints,items)
    s2={d:{int(j)-11000:b[d,j]for j in np.flatnonzero(b[d])}for d in range(2,7)}
    for d in range(2,7):
        assert sum(s2[d].values())==cross[0,d,d]
        assert all(s2[d][-j]==x for j,x in s2[d].items())
    return dict(cross=cross.tolist(),self2=s2,pooled=pool.tolist())
def step(lib,cam):
    ref={}
    for sign,tag in [(1,'plus'),(-1,'minus')]:
        start=time.process_time()
        layers=t.layers(cam,sign,'all',F(17 if sign==1 else 23,40))
        for d in reversed(range(7 if sign==1 else 6)):
            a=sum((x.get(d,[])for x in layers),[])
            h,v,z=M.arrays(a,d)
            del z
            ref[d]=sumgrid(h,v,d)
            if d>=2:
                assert 0<=v.min()<=v.max()<1<<24
                v=v.astype(np.uint32)
                assert not lib.update(d,len(h),h.ctypes.data,v.ctypes.data)
            del h,v
            print(cam,tag,d,time.process_time()-start,flush=True)
        table=emit(lib)
        table['trace']=ref.copy()
        data=json.dumps(table,separators=(',',':')).encode()
        p=here/(cam+'_'+tag+'.gz')
        if p.exists():assert gzip.decompress(p.read_bytes())==data
        else:
            with p.open('xb')as f:f.write(gzip.compress(data,mtime=0))
if __name__=='__main__':
    with native()as api:
        for cam in 'AB':
            if len(sys.argv)==1 or cam in sys.argv[1:]:step(api,cam)
