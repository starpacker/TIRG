"""Prepare energy upper bounds for all cut levels. No floating classification assumptions."""
from gamma_bound import *
import tempfile,subprocess,ctypes as ct,os
shells=[0,1,2,3,4,5,6,8,9]
def bands(api,w,h):
    ref=config('density_signed/selection'+('7'if h==7 else ''))
    path=w/f'signed{h}'
    assert digest(path)==ref['sha256']
    ptr=ct.c_void_p()
    api.energy.argtypes=[ct.c_char_p,ct.c_int,ct.c_void_p,ct.c_void_p]
    rc=api.energy(os.fsencode(path),h,bytes(shells.index(mag(u))for u in V),ct.byref(ptr))
    assert rc==0,rc
    energy=[0]*49;mass=0
    grid=10**44;counts=[0]*49
    n=0
    for P in combinations_with_replacement(range(9),h):
        t=sum(comb(x+i,i+1)for i,x in enumerate(P))
        rates=[1487+4500*shells[j]for j in P]
        p=500**(h-1)*sum(rates)*10**8
        d=48*prod(rates)
        for j in range(49):
            u=ptr.value+128*(j*12870+t)
            c=ct.c_uint64.from_address(u).value
            if not c:continue
            n+=1
            buf=ct.string_at(u,128)
            counts[j]+=c
            m=int.from_bytes(buf[8:16],'little')
            b=sum(int.from_bytes(buf[16*i+16:16*i+32],'little')<<(32*i)for i in range(5))
            energy[j]+=(p*b+d-1)//d
            mass+=(9*p*m+d-1)//d
    assert counts==ref['counts']
    return dict(sha256=ref['sha256'],n=n,scale=grid,energy=energy,all_rounding=mass,total=upper(F(sum(energy),grid)),
              tail_after_4=upper(F(sum(energy[5:]),grid)),uncertainty_norm=upper(sqrt(F(mass,grid))))
def run(w,build=bands):
    assert sys.byteorder=='little'and __debug__
    with tempfile.TemporaryDirectory(prefix='tirg-norm-energy-')as tmp:
        z=Path(tmp)
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        lib=z/('energy.dll'if os.name=='nt'else'energy.so')
        subprocess.run(cc+['-O3','-fPIC','-shared',str(home/'energy.c'),'-o',str(lib)],cwd=z,check=True)
        api=ct.CDLL(str(lib))
        try:result={str(h):build(api,w,h)for h in (7,8)}
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
    return result
if __name__=='__main__':
    result=run(Path(sys.argv[1]))
    p=home/'energy.json'
    if '--write'in sys.argv:
        with p.open('x',encoding='ascii')as f:json.dump(result,f,indent=1);f.write('\n')
    else:assert result==json.loads(p.read_bytes())
    for h,a in result.items():print(h,a['total'],a['tail_after_4'],a['uncertainty_norm'])
