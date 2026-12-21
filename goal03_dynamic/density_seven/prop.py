"""Seventh rank after the common sixth-rank Poisson correction."""
from pathlib import Path
import sys
place=Path(__file__).resolve().parent
sys.path.insert(0,str(place.parent/'density_self'))
from iterate import *
row7=struct.Struct('<7sx16sQQ')
def load7(work):
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cc=[str(zig),'cc'] if zig.exists() else [os.getenv('CC','cc')]
    lib=work/('rank.dll'if os.name=='nt'else 'rank.so')
    subprocess.run(cc+['-O3','-fPIC','-shared',str(place/'rank.c'),'-o',str(lib)],cwd=work,check=True)
    api=ct.CDLL(str(lib))
    ptr=ct.c_void_p
    api.first7.argtypes=[ptr,ptr,ptr]
    api.apply7.argtypes=[ptr,ct.c_int,ct.c_int,ct.c_int64,ct.c_int64]
    api.block7.argtypes=[ct.c_int,ct.c_int,ptr]
    api.done7.restype=None
    return api
def start(api):
    assert sys.byteorder=='little' and len(c.trans)==48
    assert all(sorted(t[:123])==list(range(123))for t in c.trans)
    assert api.first7(struct.pack('<123i',*c.w),struct.pack('<123i',*c.q),b''.join(t[:123]for t in c.trans))==0
def put(api,data,n):
    assert len(data)%24==0
    a=api.apply7(data,n,len(data)//24,c.S.lin*S//1,c.S.bias*S//1)
    assert 0<a<=2361188,a
    return a
def emit7(api,size):
    for i in range(0,size,50000):
        count=min(50000,size-i)
        buf=ct.create_string_buffer(40*count)
        assert api.block7(i,count,buf)==size
        yield buf.raw
def evaluate(rows):
    grid=10**42
    A=Counter();B=Counter();C=Counter();hits=mx=0
    digest=hashlib.sha256()
    for raw in rows:
        digest.update(raw)
        for H,z,e,count in row7.iter_unpack(raw):
            j=H.count(c.Z)
            v=abs(int.from_bytes(z,'little',signed=True))+e
            assert c.mom(H)==c.zero and H==c.canon(H)
            num=v*v*grid*c.mul(H)*500**7
            den=c.orbit(H)*S*S*prod(c.q[k] for k in H)
            ds=den*c.rate(H)
            A[j]+=(num+den-1)//den
            B[j]+=(500*num+ds-1)//ds
            C[j]+=1
            hits+=count
            mx=max(mx,e)
    return dict(unit='1e-6',terms=sum(C.values()),updates=hits,max_radius=mx,sha256=digest.hexdigest(),
                rms=root(F(sum(A.values()),grid)),negative=root(F(sum(B.values()),grid)),
                by_zero={k:[v,root(F(B[k],grid))]for k,v in sorted(C.items())})
def corrected(space,api,save=False):
    start(api)
    for n,config in zip((6,7,8),json.loads((here/'sources.json').read_bytes()),strict=True):
        data=(space/f'source{n}').read_bytes()
        assert config['n']==n and hashlib.sha256(data).hexdigest()==config['sha256']
        size=put(api,data,n)
        print(n,size,file=sys.stderr,flush=True)
    t=bytearray()
    for H,z in trial().items():
        x=z*500//c.rate(H)
        t.extend(record.pack(H,x.to_bytes(16,'little',signed=True)))
    size=put(api,bytes(t),6)
    def stream(f):
        for raw in emit7(api,size):
            if f:f.write(raw)
            yield raw
    if save:
        with (space/'out7').open('xb')as f:return evaluate(stream(f))
    return evaluate(stream(None))
def run(work,save):
    api=load7(work)
    try:return corrected(work,api,save)
    finally:
        api.done7()
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(api._handle)
if __name__=='__main__':
    if '--work'in sys.argv:
        ans=run(Path(sys.argv[sys.argv.index('--work')+1]),'--save'in sys.argv)
    else:
        with tempfile.TemporaryDirectory(prefix='tirg-r7-')as z:
            assert make(Path(z))==json.loads((here/'sources.json').read_bytes())
            ans=run(Path(z),False)
    print(json.dumps(ans,indent=1))
