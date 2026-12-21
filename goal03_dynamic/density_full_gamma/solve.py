"""Exact unsymmetrized Wick path summation. Does not load the profile."""
from collections import Counter,defaultdict
from contextlib import contextmanager
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from math import factorial,prod,lcm
from pathlib import Path
import ctypes as ct
import struct,subprocess,os,tempfile,sys,json

work=Path(__file__).resolve().parent
sys.path.insert(0,str(work.parents[1]))
from goal03_sigma.propagation import weights,legs,h,zero,g,m,beta,modes,dot,end

X=sorted(modes)
roots=bytes(X.index(k)for k in legs)
labels=dict(zip(roots,'acdd'))
name=lambda w:''.join(labels[i] for i in w)
K=[dot(x,x) for x in X]
q=[1487+4500*i for i in range(10)]
rate=lambda v:sum(q[K[i]]for i in v)
assert (h,g,m,beta)==(F(1,250),F(1,50),F(1487,500),F(103,125))
bias=-beta-beta**3/6+sum((9*g*j-beta/2)*500/q[j] for j in K)
lin=m-1-beta**2/2-sum(F(250,q[j])for j in K)
L=lcm(*q)
U=lcm(bias.denominator,lin.denominator)
alias=lambda w:bytes(sorted(w))

def terms():
    out=defaultdict(list)
    W=weights()
    assert len(W)==60
    for frames,w in W.items():
        assert 72%w.denominator==0
        z=sorted(set(frames))
        def block(x):return alias(i for i,r in zip(roots,frames)if x==r)
        E,T=block(z[0]),block(z[-1])
        assert z[0]==0 and z[-1]<=4
        s=z[1]
        if len(z)==2:
            out[E,T,b'',0].append((int(72*w),s,0,0))
        else:
            assert len(z)==3
            M=block(s)
            t=z[-1]-s
            out[E,alias(M+T),b'',0].append((int(72*w),s,0,t*rate(T)))
            out[alias(E+M),T,b'',0].append((int(72*w),t,0,s*rate(E)))
            for mode in (1,2):
                out[E,T,M,mode].append((int(72*w),s,t,0))
    assert len(out)==20
    return out

@contextmanager
def compiled():
    with tempfile.TemporaryDirectory(prefix='tirg-full-gamma-') as tmp:
        if os.name=='nt':
            zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
            cc=[str(zig),'cc']if zig.is_file()else [os.environ.get('CC','clang')]
            lib=Path(tmp)/'walk.dll'
        else:
            cc=[os.environ.get('CC','cc')]
            lib=Path(tmp)/'walk.so'
        subprocess.run(cc+['-O3','-fPIC','-shared',str(work/'walk.c'),'-o',str(lib)],
                       cwd=tmp,check=True)
        api=ct.CDLL(str(lib))
        P,I=ct.c_void_p,ct.c_int
        api.setup.argtypes=[P]
        api.walk.argtypes=[P,I,P,I,P,I,I,P]
        api.get.argtypes=[P,P,I]
        try:
            assert sys.byteorder=='little' and ct.sizeof(ct.c_int)==4
            assert api.setup((ct.c_int*369)(*(i for x in X for i in x)))==0
            yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)

@cache
def scalar(c):
    d=c%2**26
    n0,n1=(c>>26)%4,c>>28
    assert n0+n1<=3
    a=int(U*bias)**n0*int(U*lin)**n1*U**(3-n0-n1)
    ct=0
    for k in range(10):
        a*=(500*L//q[k])**(d%6)
        ct+=d%6
        d//=6
    assert d==0 and ct<=4
    return (a*L**(5-ct),ct)

def walk(api,E,T,M,b):
    stats=(ct.c_uint64*8)()
    rc=api.walk(E,len(E),T,len(T),M,len(M),b,stats)
    assert rc==0,rc
    N=stats[4]
    kt=(ct.c_uint64*N)()
    vt=ct.create_string_buffer(16*N)
    n=api.get(kt,vt,N)
    assert 0<=n<=N
    keys,vals=bytes(kt)[:8*n],bytes(vt)[:16*n]
    digest=sha256(keys+vals).hexdigest()
    out=defaultdict(int)
    for (k,),(v,) in zip(struct.iter_unpack('<Q',keys),struct.iter_unpack('16s',vals)):
        y,c=scalar(k>>27)
        assert c+len(E)<=5
        out[k%2**27]+=y*int.from_bytes(v,'little',signed=True)
    out={k:a for k,a in out.items() if a}
    return dict(stats=list(stats[:5])+[n,len(out)],sha256=digest),out

if __name__=='__main__' and '--pilot' in sys.argv:
    with compiled()as api:
        for k in sorted(terms()):
            row,v=walk(api,*k)
            print([name(x) for x in k[:3]],k[-1],row['stats'],flush=True)
    sys.exit()

D=10**70
def ceildiv(a,b):
    return -((-a)//b)

@cache
def exponential(a):
    # Exact odd/even Taylor polynomials of degree 127 and 126.
    assert 0<=a<=1250000
    v=f=1
    for k in range(127,0,-1):
        f*=125000*k
        v=f-a*v
    return D*v//f,ceildiv(D*(v+a**127),f)

@cache
def simplex(z,gap):
    if z[-1]==z[0]:
        p,q=exponential(gap*z[0])
        n=len(z)-1
        a,b=gap**n,250**n*factorial(n)
        return p*a//b,ceildiv(q*a,b)
    p,q=simplex(z[:-1],gap)
    r,s=simplex(z[1:],gap)
    div=z[-1]-z[0]
    y,w=(p-s)*500//div,ceildiv((q-r)*500,div)
    assert 0<y<=w
    return y,w

def direct(z,gap):
    # Independent integration of powers of the simplex barycentre.
    d=len(z)-1
    t=[1]+[0]*127
    for a in z:
        for i in range(1,128):
            t[i]+=t[i-1]*gap*a
    u=0
    f=1
    for i in range(127,-1,-1):
        u+=(-1)**i*t[i]*f
        if i:f*=125000*(d+i)
    f*=factorial(d)*250**d
    return D*u*gap**d//f,ceildiv(D*(u+t[127])*gap**d,f)

def unpack(k):
    return (k%8)*1487+(k//8)*4500

def enclose(core,rows,data):
    E,T,M,mode=core
    zp,zt=rate(E),rate(T)
    lo=hi=0
    for j,(k,a)in enumerate(sorted(data.items())):
        x,y,z=[unpack((k>>(9*i))%512)for i in range(3)]
        assert min(x,y)>0 and (z>0)==bool(mode)
        if mode==0:
            pre,post=(zt,x,y,zp),()
        elif mode==1:
            pre,post=(y,z,zp),(zt,x)
        else:
            pre,post=(z,zp),(zt,x,y)
        pre,post=tuple(sorted(pre)),tuple(sorted(post))
        for w,s,t,external in rows:
            p,q=simplex(pre,s)
            r,u=simplex(post,t)if t else exponential(external)
            if j==0:
                def check(terms,d,bounds):
                    v,f=direct(terms,d)
                    assert v<=bounds[1] and bounds[0]<=f
                check(pre,s,(p,q))
                if t:check(post,t,(r,u))
            b=a*w
            m,n=p*r*b,q*u*b
            lo+=min(m,n)
            hi+=max(m,n)
    factor=prod(factorial(j)for j in Counter(E).values())*prod(F(500,qk)for qk in [1487+4500*K[i]for i in E])
    cost=factor*10**6/(h*h*72*1500**3*L**5*U**3*D**2)
    return (lo*cost,hi*cost)

def enc(x,y):
    assert x<=y and y-x<F(1,10**41)
    return [end(x,False,40),end(y,True,40)]

def solve():
    data=terms()
    groups=defaultdict(lambda:[0,0])
    info=[]
    with compiled() as api:
        for core,rows in sorted(data.items()):
            meta,coeff=walk(api,*core)
            lo,hi=enclose(core,rows,coeff)
            E,T,M,mode=core
            row=dict(E=name(E),T=name(T),M=name(M),mode=mode,terms=len(rows),
                     value=enc(lo,hi),**meta)
            info.append(row)
            print(name(E),name(T),name(M),mode,row['value'][0],flush=True)
            groups[name(E)][0]+=lo
            groups[name(E)][1]+=hi
    intervals={k:enc(*v)for k,v in sorted(groups.items())}
    total=enc(*map(sum,zip(*groups.values())))
    print(intervals)
    print('micro',total)
    return dict(unit='1e-6',bias=str(bias),linear=str(lin),groups=intervals,total=total,
                stats_totals=list(map(sum,zip(*(r['stats']for r in info)))),kernels=info)

if __name__=='__main__':
    result=solve()
    dest=work/'checked.json'
    if '--write' in sys.argv:
        with dest.open('x',encoding='ascii')as f:
            json.dump(result,f,indent=1)
            f.write('\n')
    elif '--display' not in sys.argv:
        assert result==json.loads(dest.read_bytes())
