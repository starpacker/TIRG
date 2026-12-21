"""Independent shell pricing by combinadics and exact integer convolution."""
from pathlib import Path
import sys,os,tempfile,subprocess,ctypes as ct
from math import comb,isqrt
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_oct_check'))
import independent as cart
from independent import V,mag,F,json,config,digest,Counter,prod,combinations_with_replacement
assert __debug__ and sys.byteorder=='little'
def record(name,obj):
    p=here/(name+'.json')
    if '--write'in sys.argv:
        with p.open('x',encoding='ascii')as f:json.dump(obj,f,indent=1);f.write('\n')
    else:assert json.loads(p.read_bytes())==obj
def table(w,name):
    shells=[0,1,2,3,4,5,6,8,9]
    shell=bytes(shells.index(mag(k))for k in V)
    D=12870
    with tempfile.TemporaryDirectory(prefix='tirg8price-')as tmp:
        z=Path(tmp)
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        lib=z/('price.dll'if os.name=='nt'else'price.so')
        subprocess.run(cc+['-O3','-fPIC','-shared',str(here/'norm.c'),'-o',str(lib)],cwd=z,check=True)
        api=ct.CDLL(str(lib))
        try:
            out=ct.create_string_buffer(128*D)
            peaks=(ct.c_uint64*5)()
            api.sum8.argtypes=[ct.c_char_p,ct.c_char_p,ct.c_void_p,ct.c_void_p,ct.c_void_p]
            rc=api.sum8(os.fsencode(w/'b8'),os.fsencode(w/name),shell,out,peaks)
            assert rc==0,rc
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
    raw=out.raw
    groups={}
    used=set()
    for s in combinations_with_replacement(range(9),8):
        a=sum(comb(i+x,i+1)for i,x in enumerate(s))
        assert a not in used
        used.add(a)
        b=raw[128*a:128*(a+1)]
        n=int.from_bytes(b[:8],'little')
        t=sum(int.from_bytes(b[16*j+16:16*j+32],'little')<<(32*j)for j in range(7))
        if not n:assert not t;continue
        groups[tuple(shells[x]for x in s)]=(n,t)
    assert len(used)==D and sum(k for k,v in groups.values())==31142228
    return groups,list(peaks)
def root(x):
    y=(isqrt((x-1)//100)+1)if x else 0
    a=str(y).zfill(23)
    return a[:-22]+'.'+a[-22:]
def direct(w,name):
    assert digest(w/'b8')==config('density_oct/basis')['b8']
    T,peaks=table(w,name)
    W=Q=small=0
    zero=Counter();hz=Counter();rate=Counter()
    for S,(n,x)in T.items():
        q=[1487+4500*i for i in S]
        a=F(x*500**8*10**10,48*prod(q))
        b=a*500/sum(q)
        p=-(-b//1)
        W+=-(-a//1);Q+=p
        zero[S.count(0)]+=p;hz[S.count(0)]+=n
        rate[sum(q)//25000]+=p
        if sum(q)<72000:small+=p
    roll=lambda c:{str(k):root(v)for k,v in sorted(c.items())}
    summary=dict(unit='1e-6',sha256=digest(w/name),max_rad=peaks[0],nonzero=peaks[1],total=sum(hz.values()),
          tags=len(T),rms=root(W),negative=root(Q),by_zero=roll(zero),counts={str(k):v for k,v in sorted(hz.items())},
          by_rate_step50=roll(rate),below144=root(small))
    if name=='rhs8':
        assert summary==config('density_oct/checked')
    elif name.startswith('r8_'):
        step=int(name.split('_')[1])
        for path in (here.parent/'density_oct').glob('action*.json'):
            for r in json.loads(path.read_bytes())['steps']:
                if r['i']==step:assert summary==r['last']
    else:raise ValueError(name)
    return dict(price=summary,extreme=peaks[2:])
if __name__=='__main__':
    for name in [n for n in sys.argv[2:]if not n.startswith('--')]:
        result=direct(Path(sys.argv[1]),name)
        record(name,result)
        print(name,result['price']['negative'],result['extreme'],flush=True)
