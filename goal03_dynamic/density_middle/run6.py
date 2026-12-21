"""Exact rank-six feedback and a compact table of all signed coefficients."""
from source6 import *
from math import prod,factorial,isqrt,ceil
from collections import Counter,defaultdict
import ctypes as ct,os,subprocess,tempfile
MAX=165966
fmt=struct.Struct('<6s2x16sQQ')
def compile_at(path):
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cc=[str(zig),'cc'] if zig.exists() else [os.environ.get('CC','cc')]
    lib=path/('midsix.dll' if os.name=='nt' else 'midsix.so')
    subprocess.run(cc+['-O3','-fPIC','-shared',str(here/'sweep.c'),'-o',str(lib)],cwd=path,check=True)
    api=ct.CDLL(str(lib))
    ptr=ct.c_void_p
    api.initialize.argtypes=[ptr]*3
    api.push6.argtypes=[ptr,ct.c_int,ct.c_int,ct.c_int64,ct.c_int64]
    api.dump6.argtypes=[ptr]
    api.release6.restype=None
    return api
def init(api):
    assert sys.byteorder=='little'
    toInt=lambda x:struct.pack('<123i',*x)
    assert c.Z==61 and len(c.trans)==48 and all(sorted(t[:123])==list(range(123))for t in c.trans)
    assert api.initialize(toInt(c.w),toInt(c.q),b''.join(t[:123]for t in c.trans))==0
def emit(api,data,n):
    assert len(data)%24==0 and len(data)<(1<<30)
    val=api.push6(data,n,len(data)//24,c.S.lin*S//1,c.S.bias*S//1)
    assert 0<val<=MAX,val
    buf=ct.create_string_buffer(40*val)
    assert api.dump6(buf)==val
    return {H:(int.from_bytes(z,'little',signed=True),e,b)for H,z,e,b in fmt.iter_unpack(buf.raw)if b}
def positive(x):
    k=ceil(x*10**22)
    return str(k//10**22)+'.'+str(k%10**22).zfill(22)
def root(x):
    k=ceil(x*10**44)
    return positive(F(1+isqrt(k-1),10**22))if k else '0'
def price(out):
    grid=10**42
    rows=Counter()
    counts=Counter()
    for H,(z,e,b) in out.items():
        num=(abs(z)+e)**2*c.mul(H)*500**6*grid
        den=S*S*c.orbit(H)*prod(c.q[k]for k in H)
        r=c.rate(H)
        j=H.count(c.Z)
        rows[0,j]+=(num+den-1)//den
        rows[1,j]+=(num*500+den*r-1)//(den*r)
        counts[j]+=1
    return dict(terms=len(out),updates=sum(b for z,e,b in out.values()),max_error=max(e for z,e,b in out.values()),
              rms=root(F(sum(v for (t,j),v in rows.items() if t==0),grid)),
              negative=root(F(sum(v for (t,j),v in rows.items()if t==1),grid)),
              by_zero={j:[counts[j],root(F(rows[1,j],grid))]for j in sorted(counts)})
def calculate(space,api):
    init(api)
    summary={}
    sums=defaultdict(lambda:[0,0,0])
    for n,config in zip((6,7,8),json.loads((here/'sources.json').read_bytes()),strict=True):
        data=(space/f'source{n}').read_bytes()
        assert config['n']==n and hashlib.sha256(data).hexdigest()==config['sha256']
        tab=emit(api,data,n)
        summary[n]=price(tab)
        print(n,summary[n]['terms'],summary[n]['negative'],file=sys.stderr,flush=True)
        for H,(x,y,z) in tab.items():
            a=sums[H]
            a[0]+=x;a[1]+=y;a[2]+=z
        del tab
    api.release6()
    assert len(sums)<=MAX and all(k==c.canon(k)and c.mom(k)==c.zero for k in sums)
    summary['joint']=price(sums)
    result=b''.join(fmt.pack(k,z.to_bytes(16,'little',signed=True),e,b)for k,(z,e,b)in sorted(sums.items()))
    summary['sha256']=hashlib.sha256(result).hexdigest()
    summary['unit']='1e-6'
    out=here/'rows.gz'
    if '--store' in sys.argv:
        with out.open('xb') as fp:fp.write(gzip.compress(result,compresslevel=6,mtime=0))
    else:assert gzip.decompress(out.read_bytes())==result
    return summary
def run():
    if '--work' in sys.argv:
        z=Path(sys.argv[sys.argv.index('--work')+1])
        return calculate(z,compile_at(z))
    with tempfile.TemporaryDirectory(prefix='tirg-m6-')as tmp:
        z=Path(tmp)
        assert make(z)==json.loads((here/'sources.json').read_bytes())
        api=compile_at(z)
        try:return calculate(z,api)
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
if __name__=='__main__':print(json.dumps(run(),indent=1))
