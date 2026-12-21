"""Low endpoint mu <P1,U>. Terminal ranks above five are not priced here."""
from second import *
import ctypes as ct,subprocess,tempfile,struct
from contextlib import contextmanager
@contextmanager
def compiled(src='wedge_low.c'):
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cc=[str(zig),'cc'] if zig.exists() else [os.environ.get('CC','cc')]
    with tempfile.TemporaryDirectory(prefix='tirg-power-')as d:
        lib=Path(d)/('power.dll'if os.name=='nt'else 'power.so')
        subprocess.run(cc+['-O3','-fPIC','-shared',str(here/src),'-o',str(lib)],cwd=d,check=True)
        api=ct.CDLL(str(lib));ptr=ct.c_void_p
        api.init.argtypes=[ptr]*4
        api.run.argtypes=[ct.c_int,ptr,ct.c_int,ptr]
        H=basis()[0]
        buf=b''.join(struct.pack('<B5s',len(v),v)for v in H)
        assert len(H)==11593
        assert api.init(struct.pack('<123i',*c.w),struct.pack('<123i',*c.q),b''.join(g[:123]for g in c.trans),buf)==0
        yield api
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(api._handle)
def packet(B,C,D):
    def stream():
        for h,x in B.items():
            # Constant and equivariant linear modes are gradients. Remove them before pairing with v.
            if len(h)>=2:yield len(h),0,h,x,0.
        for h,(x,y)in C.items():yield len(h),2,h,x,y
        for h,x in D.items():yield len(h),3,h,x,0.
    f=struct.Struct('<BB6sdd')
    raw=b''.join(f.pack(*v) for v in stream())
    return raw
def low(api,j,B,C,D):
    raw=packet(B,C,D)
    y=np.zeros((8,11593))
    rc=api.run(j,raw,len(raw)//24,y.ctypes.data)
    assert rc==0,rc
    return c.orbit(bytes([j]))*y
def check(api,name):
    row,curve,energy=hodge(name)
    H,w,rates,X=basis()
    phi=curl(name)
    y=np.zeros((8,11593));n=Counter()
    for j,k in row.items():
        z,B,C,D=shrink(j,k)
        for a,r in z.items():n[a]+=r*c.orbit(bytes([j]))
        y+=low(api,j,B,C,D)
    norm=[sum(sqrt(n[k,d]) for k in [0,2,3])for d in range(8)]
    v,A=vectors(5)
    base=np.array([float(phi.get(h,0))+curve.get(h,0)for h in H])
    b=w*(base+y.sum(axis=0))
    z,info=st.r.gmres(A,b[1:],rtol=1e-13,atol=0.,restart=25,maxiter=10);assert info==0
    lift=st.r.high({h:round(x*st.grid)for h,x in zip(H[1:],z/(w[1:]*rates[1:]))})
    return dict(power=name,principal=float(v@(w*base)),U_by_input=(y@(v*w)).tolist(),mixed=float(v@b),
                lift={str(k):float(a)for k,a in lift.items()},norm=norm,
                second=sum(t*t for t in norm[2:])**.5,U_by_output=[float(sum(t for t,h in zip(v*w*y.sum(axis=0),H)if len(h)==i))for i in range(6)])
if __name__=='__main__':
    with compiled() as api:
        for name in sys.argv[1:]or ('ad',):
            print(json.dumps(check(api,name)),flush=True)
