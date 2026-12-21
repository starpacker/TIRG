"""Overlap decomposition with unknown signs only in a pilot positivity envelope."""
from atoms import *
import tempfile,subprocess,ctypes as ct,os
def code(x):return x[0]+x[1]*21+x[2]*441
idv=np.array([code(v)for v in modes],np.int32)
lut=np.full(32769,-1,np.int32);lut[idv+16384]=np.arange(123)
rot=np.empty((123,123),np.int32)
for j,x in enumerate(modes):
    g=next(t for t in G if t[j]==num[shell(x)])
    rot[j]=C[g]@[1,13,169]
partial=np.array([code((i,j,k))for k in range(-6,7)for j in range(-6,7)for i in range(-6,7)],np.int32)
def kernels(n,t):
    J=np.zeros((10,73,2,2197))
    B=np.zeros((10,73,2))
    m=2.974
    for a,x in enumerate(classes):
        k=code(x)
        u,v=np.mgrid[:123,:123].reshape(2,-1)
        w=lut[16384+k-idv[u]-idv[v]]
        ok=w!=-1
        u,v,w=u[ok],v[ok],w[ok]
        S=K[u]+K[v]+K[w]
        A=((m+9*K[u])*(m+9*K[v])*(m+9*K[w]))**-1.
        L=1./(m*(n+2)+9*np.add.outer(np.arange(73),np.arange(28)))
        B[a,:,0]=L@np.bincount(S,A,minlength=28)
        B[a,:,1]=L@np.bincount(S,A*t[u]*t[v]*t[w],minlength=28)
        for j,(p,T)in enumerate([(k-idv,t[u]),(idv,t[v]*t[w])]):
            V=np.bincount(S*123+u,A*T,minlength=28*123).reshape(28,123)
            idx=lut[16384+np.add.outer(p,partial)]
            values=np.where(idx<0,0,t[idx])
            J[a,:,j,:]=L@V@values
    return J,B
def init(work):
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cc=[str(zig),'cc'] if zig.exists()else[os.getenv('CC','cc')]
    lib=work/('cross.dll'if os.name=='nt'else'cross.so')
    subprocess.run(cc+['-O3','-shared','-fPIC',str(here/'cross.c'),'-o',str(lib)],cwd=work,check=True)
    a=ct.CDLL(str(lib))
    a.run.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*13
    return a
def val(b):return int.from_bytes(b,'little',signed=True)
def source(work,n,add):
    inp=work/f'source{n}'
    if add:
        assert n==7
        orig={k:val(b)for k,b in struct.iter_unpack('<7sx16s',inp.read_bytes())}
        with (work/'out7').open('rb')as g,(work/'ans7_7').open('rb')as a:
            while block:=g.read(8192*40):
                ans=a.read(len(block))
                H=np.frombuffer(block,np.uint8).reshape(-1,40)[:,:n].copy()
                rate=(4500*K[H]+1487).sum(axis=1)
                y=[orig.pop(k,0)/1e18 for k, in struct.iter_unpack('<7s33x',block)]
                adj=[val(x)/1e18 for x, in struct.iter_unpack('<16s24x',ans)]
                yield H,np.abs(y+np.asarray(adj)*500/rate)+4e-18
        assert not orig
    else:
        with inp.open('rb')as f:
            while block:=f.read(8192*24):
                H=np.frombuffer(block,np.uint8).reshape(-1,24)[:,:n].copy()
                yield H,np.array([(abs(val(x))+2)/1e18 for x, in struct.iter_unpack('<8x16s',block)])
def estimate(api,work,n,add,tilted):
    t=np.array([.8,1.,.8,.7,1.33,1.2,.76,.78,.76,.76]if tilted else [1.]*10)[classid]
    J,B=kernels(n,t)
    out=np.zeros(5)
    arrays=[classid.astype(np.int32),K.astype(np.int32),t,rot,idv,lut,J,G.astype(np.uint8),G.astype(np.uint8),B,out]
    for H,v in source(work,n,add):
        A=[H,v]+arrays
        assert all(t.flags['C_CONTIGUOUS']for t in A)
        rc=api.run(n,len(H),*(a.ctypes.data for a in A))
        assert rc==0,rc
    return dict(input=out[4]**.5,parts=np.sqrt(out[:4]).tolist(),upper=sum(out[:4])**.5,
                diagonal_times_count=(out[0]*comb(n+2,3))**.5)
def pilot(work):
    data={}
    with tempfile.TemporaryDirectory(prefix='tirg-polar-')as d:
        api=init(Path(d))
        try:
            for n,add in [(7,False),(8,False),(7,True)]:
                name='7add'if add else str(n)
                data[name]=[]
                for tilt in [False,True]:
                    a=estimate(api,work,n,add,tilt)
                    print(name,tilt,a,flush=True)
                    data[name].append(a)
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
    return data
if __name__=='__main__':
    y=pilot(Path(sys.argv[1]))
    if '--store'in sys.argv:dump(y,'cross.json')
