"""Independently price f=3 by exact interval contraction of oriented pair orbits."""
from energy import *
import audit
def readrow(buf):
    counts=struct.unpack_from('<28I',buf,464)
    return [(9*i,int.from_bytes(buf[16+16*i:32+16*i],'little',signed=True),c)for i,c in enumerate(counts)if c]
def solve(w):
    src=w/'signed7'
    assert digest(src)==config('density_signed/selection7')['sha256']and sys.byteorder=='little'
    y=Counter();err=Counter();ops=0
    with tempfile.TemporaryDirectory(prefix='tirg-f3-')as tmp:
        z=Path(tmp)
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        lib=z/('held.dll'if os.name=='nt'else'held.so')
        subprocess.run(cc+['-O3','-fPIC','-shared',str(home/'held3.c'),'-o',str(lib)],cwd=z,check=True)
        api=ct.CDLL(str(lib))
        try:
            api.held3.argtypes=[ct.c_char_p]+[ct.c_void_p]*5
            api.dropheld.restype=None
            ptr=ct.c_void_p()
            status=(ct.c_uint64*2)()
            n=api.held3(os.fsencode(src),b''.join(g[:123]for g in G),
                struct.pack('<123i',*(a+64*b+4096*c for a,b,c in V)),struct.pack('<123i',*q),ct.byref(ptr),status)
            assert n>0,n
            assert status[0]==sum(config('density_signed/selection7')['counts'][:19])
            for i in range(n):
                line=ct.string_at(ptr.value+i*576,576)
                H,x,j,g,t=struct.unpack_from('<3sBIII',line)
                if i>j:continue
                A=readrow(line)
                if not A:continue
                B=A if j==i else readrow(ct.string_at(ptr.value+j*576,576))
                if not B:continue
                p=prod(q[k]for k in H)
                u=rate(H)+6*1487
                weight=g*t*(1+(i!=j))
                for l,a,e in A:
                    for k,b,f in B:
                        key=p*(u+500*(l+k))
                        y[key]+=weight*a*b
                        err[key]+=weight*(abs(a)*f+abs(b)*e+e*f)
                        ops+=1
        finally:
            api.dropheld()
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
    center=sum(F(t*500**4,k*48*10**36)for k,t in y.items())
    margin=sum(F(t*500**4,k*48*10**36)for k,t in err.items())
    stats,rows,d=audit.inspect(home.parent/'density_signed',18,[3])
    z=rows[9,3,3,0]
    b=audit.budget(18,d,9)[1]
    assert abs(center-z)+margin<=b
    return dict(groups=n,selected=status[0],updates=status[1],products=ops,inner_bins=len(y),
                lower=audit.down(center-margin),upper=upper(center+margin),binary=str(z),
                distance_upper=upper(abs(center-z)+margin),envelope=upper(b))
if __name__=='__main__':
    result=solve(Path(sys.argv[1]))
    print(result)
    p=home/'held3.json'
    if '--write'in sys.argv:
        with p.open('x',encoding='ascii')as f:json.dump(result,f,indent=1);f.write('\n')
    else:assert result==json.loads(p.read_bytes())
