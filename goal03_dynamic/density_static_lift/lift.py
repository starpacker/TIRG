"""Second hidden divergence on each tagged shell, with a centred Hodge ball."""
from kernels import *
import ctypes as ct,os,subprocess,tempfile,struct
from contextlib import contextmanager
sys.path.insert(0,str(here_l.parent/'density_hodge_product'))
import contract as co
sys.path.insert(0,str(here_l.parent/'density_gradient_cost'))
import gradient as gr
from functools import cache
from math import perm
from collections import defaultdict
import gzip

@contextmanager
def library():
    with tempfile.TemporaryDirectory(prefix='tirg-hidden2-')as td:
        f=Path(td);lib=f/('hidden.dll' if os.name=='nt' else 'hidden.so')
        zig=f.parent/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.is_file()else[os.getenv('CC','cc')]
        subprocess.run(cc+['-O3','-shared','-fPIC',str(here_l/'directed.c'),'-o',str(lib)],cwd=td,check=True)
        dll=ct.CDLL(str(lib));v=ct.c_void_p;t=ct.c_int
        dll.init.argtypes=[v]*3;dll.prepare.argtypes=[t,v,v];dll.setup.argtypes=[t,t,v,t,v,v];dll.stream.argtypes=[t,v,v]
        dll.inspect.argtypes=[t,v,t,v]
        assert not dll.init(co.ip(co.encode(h)for h in co.vectors),co.ip(int(500*q[h])for h in co.vectors),b''.join(g[:123]for g in co.group))
        try:
            rc=dll.prepare(11592,co.entries(),co.ip([-1]*170001));assert not rc,rc
            yield dll
        finally:
            dll.release()
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(dll._handle)

def ordered():
    """All 1..4 ordered coefficients at the four visible wavevectors, once per multiset."""
    targets=set(view('A')+view('B'))
    out={i:{}for i in targets}
    z={fh.index[neg(i)]:i for i in targets}
    for W,size in fh.reps():
        n=len(W)-1
        if n==0 or not set(K[i]for i in W)&{9,18,45}:continue
        v,a,l=fh.slots(W)
        T=bytes(fh.index[i]for i in W)
        for g in fh.group:
            Z=T.translate(g)
            for i in set(Z)&z.keys():
                j=Z.index(i);k=z[i]
                b=tuple(sorted(fh.vectors[y]for y in Z[:j]+Z[j+1:]))
                s=a[W[j]]
                if b in out[k]:continue
                L={fh.vectors[x]:n*(s-a[W[t]])/l for t,x in enumerate(Z) if j!=t}
                assert len(L)==len(set(b))
                out[k][b]=v,L
    return out

def signed(Z,k,cam,w=F(1)):
    v={i for j in view(cam)for i in (j,neg(j))}
    m,f=stencil(k,v,w)
    c=Counter({diff(k,i):a for i,a in m.items()})
    h=[c[j]-H.h(diff(k,j),k)/2 for j in q]
    trace=sum(x/q[j]for j,x in c.items())
    lin=H.e0*m[O]+2*sum(x*H.g(diff(k,j),k,j)/q[j]for j,x in c.items())-Z[k,][0]
    nrows={};ne={};N={}
    for T,(p,L)in Z.items():
        n=len(T)
        if n==1:continue
        if n==2:mc=(H.e1*sum(c[j]for j in T)-trace)/2
        if n==3:mc=sum((c[j]*H.g(diff(k,j),T[l-1],T[l-2])for l,j in enumerate(T)if j in c),F())/3
        if n==4:mc=-sum((c[j]for j in T),F())/24
        assert isinstance(mc,F)
        W=[i for i in T if i not in v]
        e=mc-p
        if W:
            t=(n*e-sum(q[i]*L[i] for i in W)/2)/sum(q[i]for i in W)
        else:
            ne[T]=e
        for i in set(T):
            j=T.index(i)
            b=T[:j]+T[j+1:]
            assert b not in nrows
            nrows[b]=t if i not in v else -L[i]/2
            if i not in v:N[b]=nrows[b]+L[i]/2
        if W:
            assert sum(q[i]*(t+L[i]/2)for i in W)==n*e
    return m,f,h,lin,nrows,ne,N

def record(L):
    return b''.join(struct.pack('<B4s3xq',len(T),bytes(fh.index[i]for i in T),co.ir(x))for T,x in L.items())

def setrow(dll,k,fields):
    m,f,h,lin,nrows,ne,N=fields
    rc=dll.setup(fh.index[k],len(nrows),record(nrows),len(ne),record(ne),struct.pack('<123q',*map(co.ir,h)))
    assert not rc,rc

def ntensor(N):
    z=[[Counter()for i in range(d+1)]for d in range(4)]
    z[0][0][0]=0
    for T,x in N.items():
        d=len(T);assert d in (1,2,3)
        m=ceil(10**45*x*x*fac(d)/(prod(q[i]for i in T)*prod(fac(v)for v in Counter(T).values())))
        h=[co.encode(i)for i in T]
        for i in range(d+1):
            for b in combinations(h,i):z[d][i][sum(b)]+=m
    b=[[{t:F(x,10**45*comb(d,l))for t,x in W.items()} for l,W in enumerate(row)] for d,row in enumerate(z)]
    u=gr.budget(b)
    g={int(j):F(x)for j,x in u['moments'].items()}
    price={str(i):fmt(sq(sq(sq(g[8]+sigma*sq(g[16]))))) for i in [8]}
    price['4']=u['L4'];price['2']=u['L2']
    return price

def bank(dll,k,d):
    dst=ct.create_string_buffer(24*50000);used=(ct.c_int64*2)()
    rc=dll.stream(d,dst,used);assert not rc,rc
    data=[{}for j in range(d+1)]
    for l,r,u,v in struct.iter_unpack('<iiQQ',dst.raw[:24*used[1]]):
        assert r not in data[l]
        data[l][r]=u+(v<<64)
    assert len({F(sum(m.values()),comb(d,i))for i,m in enumerate(data)})==1
    assert list(data[0])==[0] and list(data[-1])==[co.encode(k)]
    return [used[0],[sorted(map(list,u.items()))for u in data]]

def evaluate(Z):
    B={d:[{t:F(v,(1<<104)*comb(d,j))for t,v in row}for j,row in enumerate(Z[d-1][1])]for d in range(1,7)}
    e=[fac(d)*B[d][0][0]for d in B]
    v=p.walk(B)
    u=sum(e)
    assert v>=u*u*(1+sigma*sigma)
    val=u+sigma*sq(v-u*u)
    return dict(by=[fmt(x)for x in e],g2=fmt(u),g4=fh.fmt(v,29),mu2=fmt(val),rms=fmt(sq(val)))

def setup_all(dll,orders,cam,k):
    fields=signed(orders[k],k,cam)
    m,f,h,lin,nrows,ne,N=fields
    setrow(dll,k,fields)
    x=dict(linear=str(lin),N=ntensor(N))
    l=Counter()
    for i,z in m.items():l[code(diff(k,i))]+=2*z*z/q[diff(k,i)]
    x['L']={str(j):fmt(v)for j,v in l.items()}
    return x

if __name__=='__main__':
    with library()as dll:
        orders=ordered()
        for cam in 'AB':
            for k in view(cam):
                label=cam+str(K[k])
                print('start',label,flush=True)
                head=setup_all(dll,orders,cam,k)
                print(head['N'],flush=True)
                data=[]
                for d in range(1,7):
                    x=bank(dll,k,d);data.append(x)
                    print(d,x[0],float(F(fac(d)*x[1][0][0][1],1<<104)),flush=True)
                head['value']=evaluate(data)
                print(head['value'],flush=True)
                path=here_l/(label+'.json.gz')
                if '--store'in sys.argv:
                    with gzip.open(path,'xt',encoding='ascii')as f:json.dump([head,data],f,separators=(',',':'))
                else:
                    with gzip.open(path,'rt',encoding='ascii')as f:assert [head,data]==json.load(f)
