"""Stream a fixed canonical eight-leg trial into lower-rank signed intervals."""
from pathlib import Path
from math import prod
import sys,json,struct,tempfile,subprocess,gzip,os,ctypes as ct,hashlib
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from density_seven_low import project as base
q=base.q
assert __debug__ and base.here==here.parent/'density_seven_low' and sys.byteorder=='little'
grid=base.grid
def native(stream,chunk=250000):
    assert 1<=chunk<=1000000
    digest=hashlib.sha256()
    size=0
    with tempfile.TemporaryDirectory(prefix='tirg8low-')as tmp:
        z=Path(tmp)
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        lib=z/('low.dll'if os.name=='nt'else'low.so')
        subprocess.run(cc+['-O3','-fPIC','-shared',str(here/'lower8.c'),'-o',str(lib)],cwd=z,check=True)
        api=ct.CDLL(str(lib))
        try:
            p=ct.c_void_p
            api.init8.argtypes=[p,p,p]
            api.feed8.argtypes=[p,ct.c_int]
            api.finish8.argtypes=[p,p]
            hits=ct.create_string_buffer(16)
            buffer=ct.create_string_buffer(11527*32)
            assert len(q.trans)==48 and all(set(t[:123])==set(range(123))for t in q.trans)
            assert api.init8(struct.pack('<123i',*q.w),struct.pack('<123i',*q.q),
                     b''.join(t[:123]for t in q.trans))==0
            while block:=stream.read(24*chunk):
                assert not len(block)%24
                size+=len(block)//24
                digest.update(block)
                r=api.feed8(block,len(block)//24)
                assert r==0,(r,size)
            n=api.finish8(buffer,hits)
            assert 0<n<=11527,n
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
    output={}
    calls=[0,0]
    for d,H,v,r in struct.iter_unpack('<B5s2x16sQ',buffer.raw[:32*n]):
        H=H[:d]
        assert d in (4,5) and q.canon(H)==H and q.mom(H)==q.zero and H not in output
        a=int.from_bytes(v,'little',signed=True)
        output[H]=(a-2*r,a+2*r)
        calls[5-d]+=r
    assert tuple(calls)==struct.unpack('<2Q',hits.raw)
    return output,dict(rows=size,sha256=digest.hexdigest(),paths=calls)
def record(name,T):
    dest=here/(name+'.json')
    if '--write'in sys.argv:
        with dest.open('x',encoding='ascii')as fp:json.dump(T,fp,indent=1);fp.write('\n')
    else:assert json.loads(dest.read_bytes())==T
    print(json.dumps(T,indent=1),flush=True)
def calculate(path,expected):
    with path.open('rb')as stream:out,source=native(stream)
    counts=json.loads((here/'counts.json').read_bytes())
    assert source['sha256']==expected
    assert all(source[k]==counts[k]for k in ('rows','paths')) and len(out)==11527
    rows=[[h.hex(),x,y]for h,(x,y)in sorted(out.items())]
    buf=json.dumps(rows,separators=(',',':')).encode('ascii')
    dest=here/'returned.json.gz'
    if '--write' in sys.argv:
        with dest.open('xb')as fp:fp.write(gzip.compress(buf,mtime=0))
    else:assert gzip.decompress(dest.read_bytes())==buf
    return dict(unit='1e-6',scale=grid,source=source,sha256=hashlib.sha256(buf).hexdigest(),projection=base.analyze(out))
if __name__=='__main__':record('checked',calculate(Path(sys.argv[1]),sys.argv[2]))
