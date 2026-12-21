"""Joint eighth-rank price, using the live r8_3 and independent shell sums."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_oct_force_check'))
from norm import *
import norm as price
home=Path(__file__).resolve().parent
import gzip,struct,hashlib
def meta(name):
    return json.loads((home/(name+'.json')).read_bytes())
def emit(name,x):
    f=home/(name+'.json')
    if '--write'in sys.argv:
        with f.open('x',encoding='ascii')as fp:json.dump(x,fp,indent=1);fp.write('\n')
    else:assert meta(name)==x
def signed(z):return int.from_bytes(z,'little',signed=True)
def v6():
    data=gzip.decompress((home.parent/'density_third/trial.gz').read_bytes())
    assert hashlib.sha256(data).hexdigest()==config('density_third/checked')['trial_sha256']
    assert len(data)==165966*24
    buffer=bytearray()
    for H,z in struct.iter_unpack('<6s2x16s',data):
        x=signed(z)*500//cart.rate(H)
        buffer.extend(struct.pack('<6s2x16s',H,x.to_bytes(16,'little',signed=True)))
    return bytes(buffer)
def invoke(kind,w,dest):
    assert digest(w/'b8')==config('density_oct/basis')['b8']
    if kind=='six':
        assert digest(w/'r8_3')==config('density_oct_force_check/r8_3')['price']['sha256']
        vals=v6()
    elif kind=='seven':
        assert digest(w/'ans7b')==config('density_cycle/checked')['sha256']
        assert digest(w/'back7_3')==config('density_oct/back7')['price']['sha256']
        assert digest(w/'out7')==config('density_seven/checked')['sha256']
        assert digest(w/'cycle68')==meta('cycle68')['price']['sha256']
        assert digest(w/'edges8')==config('density_oct/edges')['sha256']
    else:raise ValueError(kind)
    with tempfile.TemporaryDirectory(prefix='tirg-eighthcycle-')as tmp:
        z=Path(tmp)
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        lib=z/('raise.dll'if os.name=='nt'else'raise.so')
        subprocess.run(cc+['-O3','-fPIC','-shared',str(home/('cycle.c'if kind=='six'else'seven.c')),'-o',str(lib)],cwd=z,check=True)
        api=ct.CDLL(str(lib))
        try:
            codes=[t[0]+64*t[1]+4096*t[2]for t in V]
            api.init.argtypes=[ct.c_void_p]*3
            assert api.init(struct.pack('<123i',*codes),struct.pack('<123i',*cart.q),b''.join(g[:123]for g in cart.G))==0
            stat=(ct.c_uint64*3)()
            if kind=='six':
                api.plus6.argtypes=[ct.c_void_p]+[ct.c_char_p]*3+[ct.c_void_p]
                rc=api.plus6(vals,os.fsencode(w/'b8'),os.fsencode(w/'r8_3'),os.fsencode(dest),stat)
                assert not rc,rc
                assert stat[0]==config('density_oct/six')['updates']
                return dict(terms=stat[0],added_radius=stat[1])
            api.plus7.argtypes=[ct.c_char_p]*6+[ct.c_void_p]
            paths=[os.fsencode(w/k)for k in ('out7','back7_3','ans7b','edges8','cycle68')]
            rc=api.plus7(*paths,os.fsencode(dest),stat)
            assert not rc,rc
            assert stat[0]==config('density_oct/edges')['sevens']
            return dict(contexts=stat[0],terms=stat[1],added_radius=stat[2])
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def summarize(w,path):
    bins,peaks=price.table(w,path)
    total=small=L2=0
    zero=Counter();hz=Counter();steps=Counter()
    for shells,(n,x)in bins.items():
        rates=[1487+4500*t for t in shells]
        v=F(x*10**10*500**8,48*prod(rates))
        u=-(-(500*v/sum(rates))//1)
        total+=u;L2+=-(-v//1)
        zero[shells.count(0)]+=u
        hz[shells.count(0)]+=n
        steps[sum(rates)//25000]+=u
        if sum(rates)<72000:small+=u
    roll=lambda c:{str(k):root(v)for k,v in sorted(c.items())}
    return dict(unit='1e-6',sha256=digest(path),max_rad=peaks[0],nonzero=peaks[1],total=sum(hz.values()),
          tags=len(bins),rms=root(L2),negative=root(total),by_zero=roll(zero),counts={str(k):v for k,v in sorted(hz.items())},
          by_rate_step50=roll(steps),below144=root(small),extreme=peaks[2:])
def run(kind,w):
    name={'six':'cycle68','seven':'cycle678'}[kind]
    with tempfile.TemporaryDirectory(prefix='tirgcycle-output-')as tmp:
        dst=((w if '--export'in sys.argv else Path(tmp))/name).resolve()
        assert not dst.exists()
        summary=invoke(kind,w,dst)
        assert dst.stat().st_size==31142228*24
        summary['price']=summarize(w,dst)
        emit(name,summary)
        print(json.dumps(summary,indent=1),flush=True)
if __name__=='__main__':run(sys.argv[2],Path(sys.argv[1]))
