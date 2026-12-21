"""Stream a fixed canonical eight-leg trial into rank-six signed intervals."""
from pathlib import Path
from math import prod
import sys,json,struct,tempfile,subprocess,gzip,os,ctypes as ct,hashlib
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_middle'))
import run6 as middle
q=middle.c
assert __debug__ and middle.here==here.parent/'density_middle' and sys.byteorder=='little'
assert middle.S==10**18 and middle.fmt.format=='<6s2x16sQQ'
def native(stream,chunk=125000,exact=None):
    assert 1<=chunk<=1000000
    digest=hashlib.sha256()
    size=0
    with tempfile.TemporaryDirectory(prefix='tirg86-')as tmp:
        z=Path(tmp)
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        lib=z/('low.dll'if os.name=='nt'else'low.so')
        subprocess.run(cc+['-O3','-fPIC','-shared',str(here/'six.c'),'-o',str(lib)],cwd=z,check=True)
        api=ct.CDLL(str(lib))
        try:
            p=ct.c_void_p
            api.init6.argtypes=[p,p,p]
            api.feed6.argtypes=[p,ct.c_int]
            api.finish6.argtypes=[p,p]
            used=ct.c_int()
            buffer=ct.create_string_buffer(165966*56)
            assert len(q.trans)==48 and all(set(t[:123])==set(range(123))for t in q.trans)
            assert api.init6(struct.pack('<123i',*q.w),struct.pack('<123i',*q.q),
                     b''.join(t[:123]for t in q.trans))==0
            while block:=stream.read(24*chunk):
                assert not len(block)%24
                size+=len(block)//24
                digest.update(block)
                r=api.feed6(block,len(block)//24)
                assert r==0,(r,size)
            n=api.finish6(buffer,ct.byref(used))
            assert 0<n<=165966,n
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
    output={}
    calls=[0,0]
    p,d=q.S.lin.numerator,q.S.lin.denominator
    scale=d*10**10
    dec=lambda t:int.from_bytes(t,'little',signed=True)
    for H,a,b,u,v in struct.iter_unpack('<6s2x16s16sQQ',memoryview(buffer)[:56*n]):
        assert q.canon(H)==H and q.mom(H)==q.zero and H not in output
        m=dec(a)*p+dec(b)*d
        r=2*(u*abs(p)+v*d)
        z=(m+scale//2)//scale
        e=(abs(m-z*scale)+r+scale-1)//scale
        if exact is not None:
            assert H in exact and abs(exact[H]*scale-m)<=r and abs(z-exact[H])<=e
        output[H]=(z,e,u+v)
        calls[0]+=u;calls[1]+=v
    return output,dict(rows=size,sha256=digest.hexdigest(),paths=calls,raw_labels=used.value)
def record(name,T):
    dest=here/(name+'.json')
    if '--write'in sys.argv:
        with dest.open('x',encoding='ascii')as fp:json.dump(T,fp,indent=1);fp.write('\n')
    else:assert json.loads(dest.read_bytes())==T
    print(json.dumps(T,indent=1),flush=True)
def pack(out):
    return b''.join(middle.fmt.pack(H,z.to_bytes(16,'little',signed=True),e,k)
            for H,(z,e,k)in sorted(out.items()))
def calculate(path,expected):
    with path.open('rb')as stream:out,source=native(stream)
    counts=json.loads((here/'counts.json').read_bytes())
    assert source['sha256']==expected
    assert all(source[k]==counts[k]for k in ('rows','paths'))
    assert source['raw_labels']==7649598 and len(out)==counts['outputs']
    buf=pack(out)
    dest=here/'rows.gz'
    if '--write' in sys.argv:
        with dest.open('xb')as fp:fp.write(gzip.compress(buf,compresslevel=6,mtime=0))
    else:assert gzip.decompress(dest.read_bytes())==buf
    return dict(unit='1e-6',scale=middle.S,source=source,sha256=hashlib.sha256(buf).hexdigest(),
                projection=middle.price(out))
if __name__=='__main__':record('checked',calculate(Path(sys.argv[1]),sys.argv[2]))
