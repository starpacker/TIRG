"""Small memory residual sum for g on all orbits of rank at most four."""
from galerkin import *
import tempfile,os,ctypes as ct,subprocess,struct
from contextlib import contextmanager
from functools import cache
from itertools import combinations
from math import factorial
@contextmanager
def native(file='stream.c'):
    with tempfile.TemporaryDirectory(prefix='tirg-adjoint-')as tmp:
        path=Path(tmp)
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        lib=path/('resid.dll'if os.name=='nt'else'resid.so')
        subprocess.run(cc+['-fPIC','-O3','-shared',str(base/file),'-o',str(lib)],cwd=path,check=True)
        api=ct.CDLL(str(lib))
        p=ct.c_void_p;k=ct.c_int
        api.init.argtypes=[p,p,p,p,k,ct.c_double]
        api.init.restype=None
        api.stream.argtypes=[k,k,p,k,p,p,p,p,p]
        api.sample.argtypes=[p,k]
        api.sample.restype=ct.c_double
        try:yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def orbit(H):return {bytes(sorted(H.translate(g)))for g in c.trans}
def expand(a):
    rows=[]
    for H,y in a.items():
        if len(H)<2:continue
        for h in sorted(orbit(H)):rows.append((h,y))
    assert Counter(map(lambda r:len(r[0]),rows))=={2:62,3:1178,4:25491}
    return rows
def init(api,a):
    r=expand(a)
    data=b''.join(h.ljust(4,b'\0')+bytes([len(h)])for h,v in r)
    api.init(struct.pack('<123i',*c.w),struct.pack('<123i',*c.q),data,np.asarray([v for h,v in r],dtype='d').ctypes.data_as(ct.c_void_p),len(r),float(c.S.lin))
    return [h for h,v in r]
@cache
def weight(h):
    return 500**len(h)/(c.mul(h)*prod(c.q[i]for i in h))
def stream(api,a,raw,d,left,probe=False):
    if d==6 and left==3:
        fixed=sorted({c.canon(H[:i]+H[i+1:]) for H in a if len(H)==4 for i in range(4)})
    else:
        fixed=[H for H in a if len(H)==left]
    if probe:fixed=fixed[:3]
    right=[];off=[];ranges={}
    for H in fixed:
        code=-sum(c.w[i] for i in H)
        if code not in ranges:
            p=len(right)
            if d-left==4:
                assert code==0
                right.extend(h for h in raw if len(h)==4)
            else:
                assert d-left==3 and code in c.ix
                right.extend(h for h,j in c.replacement(code,3))
            ranges[code]=(p,len(right))
        off.append((*ranges[code],factorial(d)*c.orbit(H)//c.mul(H)))
    w=np.asarray([c.orbit(H)*weight(H)for H in fixed],dtype='d')
    z=np.asarray([weight(H)for H in right],dtype='d')
    index=np.asarray(off,dtype=np.int32)
    dst=np.zeros(4,dtype='d')
    rc=api.stream(d,left,b''.join(fixed),len(fixed),b''.join(right),index.ctypes.data,w.ctypes.data,z.ctypes.data,dst.ctypes.data)
    assert rc==0
    return dict(side=left,square=dst[0],negative=dst[1],packed_visits=int(dst[2]),ordered=dst[3])
def compare(api,a):
    # Independent transposition of the physical vertex on a small deterministic set.
    from fractions import Fraction as F
    ans=[]
    for d,left in [(6,2),(6,3),(7,3),(8,4)]:
        u=[h for h in a if len(h)==left];v=[h for h in a if len(h)==d-left]
        for i in range(9):
            H=bytes(sorted(u[(5*i+2)%len(u)]+v[(83*i+5)%len(v)]))
            if i==0:H=bytes([61])*d
            y=0.
            for t,x in enumerate(H):
                rest=H[:t]+H[t+1:]
                for j in range(4):
                    for pick in combinations(range(d-1),j):
                        A=bytes(rest[l]for l in pick)
                        T=bytes(b for l,b in enumerate(rest)if l not in pick)
                        for n in range(min(3-j,4-len(T))+1):
                            for U,b in c.vertex(x,A,n):
                                k=c.canon(T+U)
                                y+=(b/c.B)*a[k]*prod(c.q[i]/500. for i in H)/prod(c.q[i]/500. for i in k)
            cp=api.sample(H,d)
            assert abs(cp-y)<1e-9*max(1,abs(cp)),(d,H,cp,y)
            ans.append(abs(cp-y)/max(1.,abs(cp)))
    return dict(tests=len(ans),relative_or_absolute=max(ans))
def solve_all(probe=False):
    keys,W,rates,B=load()
    stats,a,g,R=low(keys,W,rates,B)
    with native()as api:
        raw=init(api,a)
        audit=compare(api,a)
        parts={}
        for d in (6,7,8):
            parts[str(d)]=[stream(api,a,raw,d,j,probe) for j in ({6:[2,3],7:[3],8:[4]}[d])]
            stats[str(d)]=dict(sum2=sum(x['square']for x in parts[str(d)]),negative2=sum(x['negative']for x in parts[str(d)]))
            print(d,stats[str(d)],file=sys.stderr,flush=True)
    n2=sum(y['negative2']for y in stats.values())
    ans=dict(probe=probe,rows=stats,channels=parts,checks=audit,negative2=n2,negative=sqrt(n2),rms=sqrt(sum(y['sum2']for y in stats.values())),sigma=sqrt(g[1:]@g[1:]),energy=g@(rates[:848]*g))
    return ans,[[H.hex(),float(v),a[H]]for H,v in zip(keys,g)]
if __name__=='__main__':
    data,rows=solve_all('--probe'in sys.argv)
    print(json.dumps(data,indent=1))
    if '--store'in sys.argv:
        assert not data['probe']
        for file,v in [('summary',data),('g',rows)]:
            with (base/(file+'.json')).open('x',encoding='ascii')as f:json.dump(v,f,indent=1);f.write('\n')
    elif not data['probe'] and (base/'summary.json').exists():
        ref=json.loads((base/'summary.json').read_bytes())
        for i in range(1,9):
            for k in ('sum2','negative2'):
                assert abs(data['rows'][str(i)][k]-ref['rows'][str(i)][k])<1e-8
