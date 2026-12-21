"""Actual 6 and 7 leg input Grams and old, momentum-specific D4 norms."""
from theta import *
from pull import divisor
from ellipse import op_series
from time import perf_counter
@contextmanager
def lib():
    with tempfile.TemporaryDirectory(prefix='tirg-kroot-')as wd:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        target=Path(wd)/('stream.dll'if os.name=='nt'else'stream.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(site0/'stream.c'),'-o',str(target)],cwd=wd,check=True)
        api=ct.CDLL(str(target))
        api.sweep.argtypes=[ct.c_int]*4+[ct.c_void_p]*10
        try:yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def ready(E):
    inp=np.load(tmp/(code(E)+'18.npz'))
    h=inp['h2']
    take=h>=128**3
    h=h[take]
    V=inp['v2'][take]
    k=z0(E)
    c=divisor(k,h)
    H=digest(h,5)
    keys=np.full((len(H),6),255,np.uint8)
    keys[:,0]=(H>=0).sum(axis=1)
    for n in (4,5):
        ok=keys[:,0]==n
        keys[ok,1:n+1]=H[ok,-n:]
    shift=np.ascontiguousarray(-.824-.36*(f.ix@f.ix.T))
    return mom,K.astype(np.int32),sym[list(f.stab((k,)))],iv,keys,np.ascontiguousarray(V*c[:,None]),shift
def run(E,n,T,N,api):
    args=ready(E)
    rows=np.zeros(5,np.uint64)
    G=np.zeros((10,64,18,18))
    args=args+(T,rows,G)
    assert all(t.flags.c_contiguous for t in args)
    assert all(t.dtype==np.float64 for t in (T,iv,args[5],args[6]))
    t0=perf_counter()
    used=api.sweep(n,int(mom[idx[active(E)]]),len(args[4]),len(args[2]),*(t.ctypes.data for t in args))
    print(code(E),n,used,rows,perf_counter()-t0,flush=True)
    assert used>0
    time=op_series(N,9000*np.arange(64)+2974*n)
    J=np.einsum('rti,arij,ruj->atu',time,G,time,optimize=True)
    op={}
    for v,(a,b)in enumerate(channels):
        m=n-a+b
        if m<4:continue
        op[f'{a}{b}']=(J[v]*factorial(a)*factorial(m)/factorial(m-b)).tolist()
    def scale(s):
        w=f.Nodes(10).w
        return sum(np.sqrt(np.maximum(0,np.einsum('ti,ij,tj->t',L,s,L)))@w for L in N.assignment(E).values())
    total=scale(J[-1])
    angular={k:scale(a)for k,a in op.items()}
    print('input',total,angular,flush=True)
    return dict(active=used,stats=code_w(rows),degree=n,input=J[-1].tolist(),scale=total,price=angular,matrices=op)
def verify(m,r):
    np.testing.assert_array_equal(m['stats'],r['stats'])
    np.testing.assert_allclose(m['scale'],r['scale'],rtol=3e-7)
    for k,a in m['price'].items():np.testing.assert_allclose(a,r['price'][k],rtol=3e-7)
if __name__=='__main__':
    N=Time(18);T=ordered()
    with lib()as api:
        for n in (6,7):
            if '--six'in sys.argv and n!=6:continue
            if '--seven'in sys.argv and n!=7:continue
            for E in selected():
                if n==7 and code(E)=='dac':continue
                if '--a'in sys.argv and code(E)!='ddc':continue
                if '--d'in sys.argv and code(E)!='dac':continue
                p=site0/(code(E)+str(n)+'.json')
                x=run(E,n,T,N,api)
                if '--store'in sys.argv:
                    with p.open('x')as g:json.dump(x,g,separators=(',',':'));g.write('\n')
                else:verify(x,json.loads(p.read_bytes()))
