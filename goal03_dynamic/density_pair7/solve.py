"""Integer seventh-rank feedback with shared five-slot inputs."""
from pathlib import Path
import sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'density_seven'))
from prop import *
pair=struct.Struct('<16s16sQ')
def load(work):
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
    lib=work/('slice.dll'if os.name=='nt'else 'slice.so')
    subprocess.run(cc+['-O3','-fPIC','-shared',str(folder/'slice.c'),'-o',str(lib)],cwd=work,check=True)
    api=ct.CDLL(str(lib))
    ptr=ct.c_void_p
    api.setup7.argtypes=[ct.c_int,ptr,ptr,ptr]
    api.solve7.argtypes=[ptr,ct.c_int64,ct.c_int,ptr]
    api.close7.restype=None
    return api
def call(api,raw,steps):
    assert len(raw)%40==0 and sys.byteorder=='little'
    n=len(raw)//40
    args=struct.pack('<123i',*c.q),b''.join(t[:123]for t in c.trans)
    contexts=api.setup7(n,raw,*args)
    assert contexts>0,contexts
    print('five-slot bins',contexts,file=sys.stderr,flush=True)
    buf=ct.create_string_buffer(len(raw))
    edges=api.solve7(raw,c.S.lin*S//1,steps,buf)
    assert edges>0,edges
    api.close7()
    print('incidences',edges,file=sys.stderr,flush=True)
    return contexts,edges,buf.raw
def main(work,steps,keep):
    reference=json.loads((place/'checked.json').read_bytes())
    raw=(work/'out7').read_bytes()
    assert len(raw)==40*2361188 and hashlib.sha256(raw).hexdigest()==reference['sha256']
    api=load(work)
    try:n,k,answer=call(api,raw,steps)
    finally:
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(api._handle)
    if keep:
        with (work/f'ans7_{steps}').open('xb')as f:f.write(answer)
    grid=10**42
    nr,ng,nv=Counter(),Counter(),Counter()
    mx=0
    for (H,g,b,h),(x,z,e) in zip(row7.iter_unpack(raw),pair.iter_unpack(answer),strict=True):
        j=H.count(61)
        mid=int.from_bytes(z,'little',signed=True)
        val=int.from_bytes(x,'little',signed=True)
        dv=abs(mid)+e
        mul=grid*c.mul(H)*500**7
        den=c.orbit(H)*S*S*prod(c.q[a]for a in H)
        ds=den*c.rate(H)
        a=dv*dv*mul
        nr[j]+=(a*500+ds-1)//ds
        ng[j]+=(a+den-1)//den
        nv[j]+=(val*val*mul*500+ds-1)//ds
        mx=max(mx,e)
    E=F(json.loads((folder.parent/'density_high'/'summary.json').read_bytes())['bands']['144']['energy'])
    return dict(unit='1e-6',rows=len(raw)//40,stems=n,edges=k,iterations=steps,
               sha256=hashlib.sha256(answer).hexdigest(),max_error_units=mx,
               trial_negative=root(F(sum(nv.values()),grid)),rms=root(F(sum(ng.values()),grid)),
               residual_negative=root(F(sum(nr.values()),grid)),physical=root(E*F(sum(nr.values()),grid)),
               residual_by_zero={k:root(F(x,grid)) for k,x in sorted(nr.items())},other_orders_open=True)
if __name__=='__main__':
    print(json.dumps(main(Path(sys.argv[1]),int(sys.argv[2]),'--save' in sys.argv),indent=1))
