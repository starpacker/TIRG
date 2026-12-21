"""Replay the complete action on a trial and test selected columns against exact Wick substitutions."""
from propose_rank import *
from contextlib import contextmanager
import tempfile,subprocess,os,ctypes as ct,struct,time
from fractions import Fraction as F
from math import ceil
bias=1419109492866404
linear=-58769888224593
dtype=np.dtype('<u8,<i4,<i4,<i8')
G=1<<46
Y=10**8
@contextmanager
def native():
    p=ct.c_void_p;i=ct.c_int;l=ct.c_int64
    with tempfile.TemporaryDirectory(prefix='tirg-sparse-')as td:
        z=Path(td).parent/'tirg22zig/ziglang/zig.exe'
        cc=[str(z),'cc']if z.exists()else[os.getenv('CC','cc')]
        lib=Path(td)/('p.dll' if os.name=='nt'else'p.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(here/'walk.c'),'-o',str(lib)],cwd=td,check=True)
        a=ct.CDLL(str(lib))
        a.init.argtypes=[p]*3
        a.apply.argtypes=[i,i,l,l,p,i,ct.c_char_p,p]
        assert not a.init(struct.pack('<123i',*codes),struct.pack('<123i',*q),b''.join(transforms))
        try:yield a
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(a._handle)
def encode(h):
    v=0
    for j in h[:-1]:v=(v<<7)+j
    return v
def write(api,trial,folder,n,start):
    path=folder/('rank%d.bin'%n)
    assert not path.exists()
    st=time.monotonic()
    inp=b''.join(struct.pack('<q8s',t,h.ljust(8,b'\xff'))for h,t in trial.items())
    z=(ct.c_int64*2)()
    for log in range(start,28):
        rc=api.apply(n,log,bias,linear,inp,len(trial),os.fsencode(path),z)
        if not rc:break
        line=(here/'apply.c').read_text().splitlines()[-rc-1]
        assert '++used' in line,(rc,line)
        assert not path.exists()
        print('expand',n,log,flush=True)
    assert rc==0
    assert path.stat().st_size==24*z[0]
    data=np.fromfile(path,dtype)
    data.sort(order='f0')
    assert np.all(np.diff(data['f0'].view('i8'))>0)
    data.tofile(path)
    val=data['f3']/G
    gap=data['f2']/G
    print('rank',n,z[:],float(val@val),float(np.linalg.norm(gap)),round(time.monotonic()-st,2),flush=True)
    return data
def test(api,trial):
    sys.path.insert(0,str(here.parent/'density_phase_current'))
    from graph import c
    assert c.q==tuple(q)and c.w==tuple(codes)
    assert abs(c.S.bias*10**18-bias)<=F(1,2)and abs(c.S.lin*10**18-linear)<=F(1,2)
    assert set(t[:123]for t in c.trans)==set(transforms)
    keep={h:t for n in [7,8]for h,t in [next((j,x)for j,x in trial.items()if len(j)==n)]}
    for n in (7,8):
        for h,t in trial.items():
            if len(h)==n and h.count(61)==0:
                keep[h]=t
                break
    D=Counter()
    for h,t in keep.items():
        for u,v in c.column(h).items():D[u]+=v*t
    checks=0
    with tempfile.TemporaryDirectory(prefix='tirg-rank-test-')as td:
        for n in range(3,11):
            a=write(api,keep,Path(td),n,16)
            ref={encode(h):(h,x)for h,x in D.items()if len(h)==n}
            assert set(a['f0'].tolist())>=ref.keys()
            for label,rate,err,y in a.tolist():
                if label not in ref:
                    assert abs(y)<=err
                    continue
                h,v=ref[label]
                assert rate==c.rate(h)
                square=F(v*v*mult(h)*500**(n+1)*G**2,c.B**2*Y**2*len(orbit(h))*rate*prod(q[j]for j in h))
                lo,hi=(y-err,y+err) if v>=0 else(-y-err,-y+err)
                assert hi>=0 and max(0,lo)**2<=square<=hi**2,(n,h,y,err,v/c.B)
                checks+=1
    print('checked all',checks,'components',[(h.hex(),t)for h,t in keep.items()])
if __name__=='__main__':
    dest=Path(sys.argv[1])
    trial={bytes.fromhex(h):t for h,t in json.loads((dest/'trial.json').read_bytes()).items()}
    with native()as a:
        if '--test'in sys.argv:test(a,trial)
        if '--all'in sys.argv:
            for n,l in enumerate([0,0,0,12,16,18,19,20,22,23,24]):
                if len(trial)>5000 and n>=3:l=[12,16,18,19,22,22,25,26][n-3]
                if n>=3 and not (dest/('rank%d.bin'%n)).exists():write(a,trial,dest,n,l)
