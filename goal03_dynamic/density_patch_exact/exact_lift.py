"""Exact lifted norm for the additive low-degree control, with optional spectral overlap."""
from pathlib import Path
import sys,os,tempfile,struct,subprocess,ctypes as ct,gzip,json,hashlib
from math import isqrt,prod,factorial
from collections import Counter
place=Path(__file__).resolve().parent
sys.path.insert(0,str(place.parent/'density_patch'))
import patch_low as pl
from patch_low import c,F,s,grid,root,up,down
assert __debug__ and grid==10**28 and sys.byteorder=='little'
scale=150000*grid
G=10**44
row=struct.Struct('<7sB16sqIBB2x')

def compile_lift(tmp):
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
    lib=tmp/('lift.dll'if os.name=='nt'else'lift.so')
    subprocess.run(cc+['-O3','-fPIC','-shared',str(place/'lift.c'),'-o',str(lib)],cwd=tmp,check=True)
    api=ct.CDLL(str(lib))
    p,i=ct.c_void_p,ct.c_int
    api.setup.argtypes=[p,p,p]
    api.apply.argtypes=[p,i,i]
    api.correlate.argtypes=[p,i]
    api.extract.argtypes=[p,i,i]
    api.done.restype=None
    return api
def run_api(api,trial,overlap=None):
    assert len(c.trans)==48 and len(trial)==11592
    assert all(sorted(t[:123])==list(range(123))for t in c.trans)
    assert api.setup(struct.pack('<123i',*c.w),struct.pack('<123i',*c.q),b''.join(t[:123]for t in c.trans))==0
    for n in (4,5):
        buf=bytearray()
        for H,x in sorted(trial.items()):
            if len(H)!=n:continue
            assert H==c.canon(H) and c.mom(H)==c.zero
            buf.extend(H.ljust(8,b'\0')+x.to_bytes(16,'little',signed=True))
        nm=api.apply(bytes(buf),len(buf)//24,n)
        assert nm>0,nm
        print('degree',n,'union',nm,file=sys.stderr,flush=True)
    if overlap:
        count=0
        for j in range(128):
            data=(overlap/('d'+str(j))).read_bytes()
            assert len(data)%34==0
            a=api.correlate(data,len(data)//34)
            assert a>=0,a
            count+=a
        print('matched',count,file=sys.stderr,flush=True)
    for off in range(0,nm,40000):
        size=min(40000,nm-off)
        b=ct.create_string_buffer(40*size)
        note=api.extract(b,off,size)
        assert note==nm,note
        yield b.raw

def measure(batches,overlap,base):
    sq=Counter()
    var=Counter()
    counts=Counter()
    orders=Counter()
    cross=Counter()
    seen=Counter()
    digest=hashlib.sha256()
    touches=Counter()
    active=Counter()
    for batch in batches:
        if not overlap:digest.update(batch)
        for h,n,v,prior,k,orbit,hit in row.iter_unpack(batch):
            H=h[:n]
            x=int.from_bytes(v,'little',signed=True)
            m=n,H.count(61)
            counts[m]+=1
            orders[n]+=orbit
            touches[n]+=k
            active[n]+=int(x!=0)
            if not x:continue
            multi=1
            a=1
            for i in range(1,n):
                a=a+1 if H[i]==H[i-1] else 1
                multi*=a
            num=x*x*multi*500**n
            den=orbit*prod(c.q[i]for i in H)*scale**2
            rate=c.rate(H)
            sq[m]+=-((-num*500*G)//(den*rate))
            var[m]+=-((-num*G)//den)
            if hit:
                seen[n]+=1
                z=isqrt(num*10**48//den)
                if x<0:z=-z
                cross[n]+=(500*z*prior)//rate
    budget=s.read('density_fifth/six_budget')['burnside']
    by={}
    for n in (6,7):
        assert sum(v for (j,o),v in counts.items()if j==n)==budget[str(n)]['with_zeros']
        assert orders[n]==budget[str(n)]['all_targets']
        h=root(F(sum(v for (j,o),v in sq.items()if j==n),G))
        g=root(F(sum(v for (j,o),v in var.items()if j==n),G))
        by[n]=dict(active=active[n],updates=touches[n],words=orders[n],negative=up(h),rms=up(g),
                   by_zero={o:[count,up(root(F(sq[j,o],G)))]for (j,o),count in sorted(counts.items())if j==n})
    report=base['shared']
    low=F(report['increment_residual'])
    energy=F(s.read('density_high/summary')['bands']['144']['energy'])
    h=root(F(sum(sq.values()),G)+low**2)
    fee=root(energy)*h
    left,right=map(F,report['increment_center'])
    ans=dict(unit='1e-6',signed_lift_denominator=scale,by_degree=by,low_residual=up(low),
             center=report['increment_center'],negative=up(h),physical=up(fee),interval=[down(left-fee),up(right+fee)])
    if overlap:
        old=s.read('density_lowplan/checked')
        assert old['error_units']<2*10**7 and h<1 and F(old['negative'])<1
        pad=F('1e-13')
        oldh=F(old['negative'])
        total=F(sum(cross.values()),10**42)
        error=pad+oldh*low
        mixed=root(oldh**2+h**2+2*(total+error))
        ans['overlap']=dict(hits=seen,dot={n:[down(F(cross[n],10**42)-pad),up(F(cross[n],10**42)+pad)]for n in (6,7)},
          all_dot=[down(total-error),up(total+error)],combined_negative=up(mixed),
          combined_fee=up(root(energy)*mixed),separate_fee=up(root(energy)*(oldh+h)))
    else:ans['sha256']=digest.hexdigest()
    return ans
def lift(trial,report,overlap=None):
    with tempfile.TemporaryDirectory(prefix='tirg-exact-lift-') as rootdir:
        api=compile_lift(Path(rootdir))
        try:return measure(run_api(api,trial,overlap),overlap,report)
        finally:
            api.done()
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def main():
    overlap=Path(sys.argv[sys.argv.index('--overlap')+1]) if '--overlap'in sys.argv else None
    t={bytes.fromhex(h):x for h,x in json.loads(gzip.decompress((pl.here/'joint_control.json.gz').read_bytes()))}
    return lift(t,s.read('density_patch/joint'),overlap)
if __name__=='__main__':print(json.dumps(main(),indent=1))
