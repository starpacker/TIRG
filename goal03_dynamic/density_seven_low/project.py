"""Signed stationary projection of v7 to ranks three through five."""
from fractions import Fraction as F
from pathlib import Path
from math import ceil,prod,isqrt
from collections import Counter
import sys,json,struct,tempfile,subprocess,gzip,os,ctypes as ct,hashlib
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'cubic_control'))
import quick as q
assert __debug__ and q.here==here.parent/'cubic_control'
grid=10**28
def read(z):return json.loads((here.parent/(z+'.json')).read_bytes())
def fixed(x):
    z=str(abs(x)).zfill(29)
    return ('-'if x<0 else '')+z[:-28]+'.'+z[-28:]
def up(x):return fixed(ceil(x*grid))
def down(x):return fixed(x*grid//1)
def sqrt(x):return F(isqrt((x.numerator*grid**2-1)//x.denominator)+1,grid)if x else F()
def roots(work):
    ref=read('density_seven/checked')
    v=read('density_pair7/checked')
    assert v['iterations']==7 and v['rows']==ref['terms']==2361188 and sys.byteorder=='little'
    x=(work/'out7').read_bytes()
    y=(work/'ans7_7').read_bytes()
    assert len(x)==len(y)==40*v['rows']
    assert hashlib.sha256(x).hexdigest()==ref['sha256']
    assert hashlib.sha256(y).hexdigest()==v['sha256']
    return x,y
def native(x,y):
    assert len(x)==len(y) and len(x)%40==0
    with tempfile.TemporaryDirectory(prefix='tirg7low-')as tmp:
        z=Path(tmp)
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        lib=z/('low.dll'if os.name=='nt'else'low.so')
        subprocess.run(cc+['-O3','-fPIC','-shared',str(here/'lower.c'),'-o',str(lib)],cwd=z,check=True)
        api=ct.CDLL(str(lib))
        try:
            p=ct.c_void_p
            api.transfer.argtypes=[p,p,ct.c_int,p,p,p,p,p]
            hits=ct.create_string_buffer(32)
            buffer=ct.create_string_buffer(11581*56)
            assert len(q.trans)==48 and all(set(t[:123])==set(range(123))for t in q.trans)
            n=api.transfer(x,y,len(x)//40,struct.pack('<123i',*q.w),struct.pack('<123i',*q.q),
                           b''.join(t[:123]for t in q.trans),buffer,hits)
            assert 0<n<=11581,n
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
    output={}
    dec=lambda u:int.from_bytes(u,'little',signed=True)
    calls=0
    for d,H,v,u,r,t in struct.iter_unpack('<B5s2x16s16sQQ',buffer.raw[:56*n]):
        H=H[:d]
        assert 3<=d<=5 and q.canon(H)==H and q.mom(H)==q.zero and H not in output
        a=dec(v)+q.S.lin*dec(u)
        b=2*(r+t*abs(q.S.lin))
        output[H]=((a-b)//1,ceil(a+b))
        calls+=r+t
    nums=struct.unpack('<4Q',hits.raw)
    assert calls==sum(nums) and nums[1]==nums[2]
    return output,list(nums)
def analyze(out):
    E=Counter();mean=[F(),F()];width=0
    for H,(x,y) in out.items():
        a,b=F(x,grid),F(y,grid)
        assert a<=b
        width=max(width,y-x)
        lam=F(q.rate(H),500)
        w=F(q.mul(H)*500**len(H),q.orbit(H)*prod(q.q[k]for k in H))
        E[len(H)]+=max(a*a,b*b)*w/lam
        if len(H)<=4:
            v=q.S.final(q.dec(H),())/lam
            mean[0]+=min(v*a,v*b)
            mean[1]+=max(v*a,v*b)
    return dict(size=len(out),second_center=[down(mean[0]),up(mean[1])],
                negative=up(sqrt(sum(E.values()))),by_rank={str(k):up(sqrt(v))for k,v in sorted(E.items())},
                max_width_units=width)
def record(name,T):
    dest=here/(name+'.json')
    if '--write'in sys.argv:
        with dest.open('x',encoding='ascii')as fp:json.dump(T,fp,indent=1);fp.write('\n')
    else:assert json.loads(dest.read_bytes())==T
    print(json.dumps(T,indent=1),flush=True)
def calculate(work):
    out,hits=native(*roots(work))
    rows=[[h.hex(),x,y]for h,(x,y)in sorted(out.items())]
    buf=json.dumps(rows,separators=(',',':')).encode('ascii')
    dest=here/'returned.json.gz'
    if '--write' in sys.argv:
        with dest.open('xb')as fp:fp.write(gzip.compress(buf,mtime=0))
    else:assert gzip.decompress(dest.read_bytes())==buf
    return dict(unit='1e-6',scale=grid,paths=hits,sha256=hashlib.sha256(buf).hexdigest(),projection=analyze(out))
if __name__=='__main__':record('checked',calculate(Path(sys.argv[1])))
