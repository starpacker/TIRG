from direct import *
sys.path.insert(0,str(base.parent/'density_history_schmidt'))
from contextlib import contextmanager
import ctypes as ct,os,tempfile,subprocess
import numpy as np
@contextmanager
def tool():
    with tempfile.TemporaryDirectory(prefix='history-reverse-') as td:
        z=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(z),'cc']if z.exists()else[os.getenv('CC','cc')]
        so=Path(td)/('p.dll' if os.name=='nt' else 'p.so')
        subprocess.run(cc+['-fPIC','-O3','-shared',str(base/'fourth.c'),'-o',str(so)],cwd=td,check=True)
        api=ct.CDLL(str(so))
        k=ct.c_int;p=ct.c_void_p
        api.fourth.argtypes=[k,k,p,p,k,p,k,p]
        api.fourth.restype=k
        try:yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
grid=10**9
def columns(Z):
    D=defaultdict(list);rad=Counter();mass=0
    for H,y in Z.items():
        if not y: continue
        d=len(H)
        val=y*y*grid**2/prod(q[i]for i in H)
        b=isqrt(val.numerator//val.denominator)
        if (b+F(1,2))**2<val:b+=1
        mult=prod(fac(i)for i in Counter(H).values())
        mass+=mult*b*b
        rad[d]+=mult
        v=[idx[i]for i in H]
        for j in range(1<<d):
            I=tuple(t for i,t in enumerate(v)if j&(1<<i))
            U=tuple(t for i,t in enumerate(v)if not j&(1<<i))

            D[I].append((U,b if y>0 else -b))
    W=[];X=[];G=defaultdict(list)
    for I,L in D.items():
        f=prod(fac(i)for i in Counter(I).values())
        R=defaultdict(Counter)
        for H,x in L:R[len(H)][H,x]+=1
        S=[]
        for rank,g in R.items():
            lo=len(W)
            for (H,x),m in g.items():
                W.append(H+(0,)*(5-rank));X.append(x*m)
            S.append((rank,lo,len(W)))
        for U,V in product(S,repeat=2):
            G[U[0]+V[0]].append((f,*U,*V))
    price=sum(sq(F(v*3**i,4*grid**2))for i,v in rad.items())
    return np.array(W,'u1'),np.array(X,'i8'),G,price,F(mass,grid**2)
def fourth(api,Z):
    W,X,G,err,mass=columns(Z)
    n=len(W)
    dct={};m=cov(Z)
    for d,g in sorted(G.items()):
        a=np.array(g,'i4')
        count=sum((k-j)*(p-o)for _,_,j,k,_,o,p in g)
        u=np.zeros(2,'u8')
        size=api.fourth(d,n,W.ctypes.data,X.ctypes.data,len(g),a.ctypes.data,count,u.ctypes.data)
        z=F(int(u[0])+(int(u[1])<<64),grid**4)
        if d==0:assert z==mass*mass
        dct[str(d)]=dict(records=count,words=size,v4=fmt(z))
    var=sum(F(v['v4'])for v in dct.values())
    hi=(sq(sq(var))+err)**4
    mu=sq(m+sigma*sq(hi-m*m))
    return dict(records=dct,gauss2=fmt(m),gauss4=fmt(hi),norm=fmt(mu),rounding=fmt(err))
def run_exact(api):
    return {k:fourth(api,marked(W,-1))for k,W in [('F0',X),('G0',Y)]}
if __name__=='__main__':
    with tool()as api:z=run_exact(api)
    print([(k,v['gauss4'],v['norm'])for k,v in z.items()])
    f=base/'exact.json'
    if '--write'in sys.argv:
        with f.open('x',encoding='ascii')as fp:json.dump(z,fp,indent=2);fp.write('\n')
    else:assert z==json.loads(f.read_bytes())
