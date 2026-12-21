"""Second hidden divergence after one finite-lag OU averaging."""
from pathlib import Path
import sys
here_t=Path(__file__).resolve().parent
sys.path[:0]=[str(here_t.parent/d)for d in ('density_static_lift','density_odd_audit')]
from price import *
import words as ow
assert Path(ow.__file__)==here_t.parent/'density_odd_audit'/'words.py'
assert q==ow.q and view('A')==list(ow.camera)
from collections import defaultdict
from functools import cache
@contextmanager
def lightlib(source='lag.c'):
    with tempfile.TemporaryDirectory(prefix='tirg-mark-')as td:
        f=Path(td);lib=f/('lag.dll' if os.name=='nt'else'lag.so')
        zig=f.parent/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.is_file()else[os.getenv('CC','cc')]
        subprocess.run(cc+['-O3','-shared','-fPIC',str(here_t/source),'-o',str(lib)],cwd=td,check=True)
        dll=ct.CDLL(str(lib));v=ct.c_void_p;t=ct.c_int
        dll.init.argtypes=[v]*3;dll.initialize.argtypes=[t,v];dll.setup.argtypes=[t,t,v,t,v,v];dll.stream.argtypes=[t,v,v]
        dll.inspect.argtypes=[t,v,t,v]
        assert not dll.init(co.ip(co.encode(h)for h in co.vectors),co.ip(int(500*q[h])for h in co.vectors),b''.join(g[:123]for g in co.group))
        try:
            rc=dll.initialize(11592,co.entries());assert not rc,rc
            yield dll
        finally:
            dll.release()
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(dll._handle)
def modes_p():
    m={fh.index[neg(i)]:i for i in ow.camera}
    out={i:{}for i in ow.camera}
    for W,s in fh.reps():
        if len(W)==1 or not {9,18,45}&set(K[i]for i in W):continue
        v=fh.slots(W)[0]
        assert isinstance(v,F)
        g=fh.images(bytes(fh.index[i]for i in W))
        assert len(g)==s
        for T in g:
            for z in m.keys()&set(T):
                w=tuple(fh.vectors[i]for i in T.replace(bytes([z]),b'',1))
                assert w not in out[m[z]]
                out[m[z]][w]=v
    return out
def stencil2(k,P):
    m=ow.primitive(k,1)
    M=[m.get(diff(k,j),F())for j in q]
    E,N={},{}
    power=F()
    for T,v in P.items():
        d=len(T)
        z=ow.MC(k,T,m)-v*ow.avg(q[k],sum(q[i]for i in T))
        if d==1:c=z;continue
        power+=fac(d)**2*z*z/(prod(fac(j)for j in Counter(T).values())*prod(q[i]for i in T))
        R=[i for i in T if i not in ow.visible]
        if not R:E[T]=z;continue
        diffc=d*z/sum(q[i]for i in R)
        for i in set(R):
            j=T.index(i)
            U=T[:j]+T[j+1:]
            assert U not in N
            N[U]=diffc
    ref=fh.read('density_odd_center/signed1')['rows'][str(K[k])]
    assert fmt(power)==ref['mass'] and c==F(ref['c'])
    assert len(P)==fh.read('density_odd_center/center')[str(K[k])]['words']
    return m,{},M,c,N,E,N
def moments(N):
    B=[[Counter()for i in range(d+1)]for d in range(4)]
    B[0][0][0]=0
    for T,x in N.items():
        d=len(T)
        v=ceil(10**45*x*x*fac(d)/(prod(q[i]for i in T)*prod(fac(r)for r in Counter(T).values())))
        a=tuple(co.encode(i)for i in T)
        for l,row in enumerate(B[d]):
            for w in combinations(a,l):
                row[sum(w)]+=v
    B=[[{i:F(v,10**45*comb(d,j))for i,v in row.items()}for j,row in enumerate(A)]for d,A in enumerate(B)]
    z=gr.budget(B)
    return z
def work(dll,k,P):
    fields=stencil2(k,P)
    setrow(dll,k,fields)
    z=moments(fields[-1])
    bank0=[]
    print('start',K[k],z['L4'],flush=True)
    for d in range(1,7):
        x=bank(dll,k,d)
        bank0.append(x)
        print(d,x[0],float(F(fac(d)*x[1][0][0][1],1<<104)),flush=True)
    val=evaluate(bank0)
    print(val,flush=True)
    return dict(count=len(P),linear=str(fields[3]),N=z,base=val,bins=bank0)
def main():
    with lightlib()as dll:
        P=modes_p()
        for k in ow.camera:
            f=here_t/(str(K[k])+'.json.gz')
            z=work(dll,k,P[k])
            if '--store'in sys.argv:
                with gzip.open(f,'xt',encoding='ascii')as t:json.dump(z,t,separators=(',',':'))
            else:
                with gzip.open(f,'rt',encoding='ascii')as t:assert z==json.load(t)
if __name__=='__main__':main()
