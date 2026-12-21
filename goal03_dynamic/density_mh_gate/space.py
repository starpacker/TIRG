"""Real orthogonal Fourier coordinates on the 13^3 auxiliary torus.
The first 62 columns are constant/cosine, the next 61 sine."""
from pathlib import Path
import sys,os,time,tempfile,ctypes as ct,subprocess,threading
import numpy as np
import itertools,math
here=Path(__file__).resolve().parent
n=123
def index3(v):return (np.asarray(v)%13)@np.array([169,13,1])
a=np.arange(13)
g=np.where(a<=6,a,a-13)
p=np.asarray(list(itertools.product(g,repeat=3)))
f=(p*p).sum(1)
q=(1+9*f)*(f<=9)
k=np.array([x for x in p if x@x<=9 and tuple(x)>=tuple(-x)])
N=len(p)
ix=index3(k)
ix=np.r_[ix,ix[1:]]
Q=q[ix].astype(float)
assert len(Q)==123 and len(k)==62 and Q[0]==1
angle=2*np.pi*a[:,None]*np.abs(g[None,:])/13
axis=np.where(g==0,1.,np.sqrt(2)*np.where(g>0,np.cos(angle),np.sin(angle)))
assert np.max(abs(axis.T@axis/13-np.eye(13)))<4e-15
def cart(w):
    r=[]
    for u in itertools.product(*[([abs(x),-abs(x)] if x else [0]) for x in w]):
        c=1.
        for z,y in zip(w,u):
            if z:c*=(-1j*np.sign(z) if y<0 else 1)/np.sqrt(2)
        r.append((index3(u),c))
    return r
def table():
    # normal coordinates = (1, sqrt2 Re, -sqrt2 Im) on the half-spectrum
    j=np.zeros((N,2,4),np.int32)
    v=np.zeros((N,2,4))
    for i,w in enumerate(p):
        nr=[0,0]
        for l,c in cart(w):
            for u,z in enumerate([c.real,c.imag]):
                if z:
                    a=nr[u];nr[u]+=1
                    j[i,u,a]=l;v[i,u,a]=z
    c=np.r_[np.zeros(62,int),np.ones(61,int)]
    rout=j[ix,c,:]
    scale=[1]+[np.sqrt(2)]*61+[-np.sqrt(2)]*61
    wout=v[ix,c,:]*np.asarray(scale)[:,None]
    d=np.zeros((n,N))
    for i in range(n):
        for t,z in zip(rout[i],wout[i]):d[i,t]+=z
    assert np.max(abs(d@d.T-np.eye(n)))<3.e-15
    return j,v,rout,wout
def shells():
    u=(q>0).reshape(13,13,13)
    b=np.fft.ifftn(u,norm='forward').real
    c=np.fft.ifftn(q.reshape(u.shape),norm='forward').real
    d=np.fft.ifftn(q.reshape(u.shape)**2,norm='forward').real
    def four(x):
        y=np.fft.fftn(x,norm='forward').real.ravel()
        assert np.max(abs(np.rint(y)-y))<1.e-4
        return np.rint(y)
    k2=four(b*b)
    k3=four(b**3)[ix]
    l3=four(3*b*b*c)[ix]
    m3=four(3*b*b*d+6*b*c*c)[ix]
    assert [v.sum() for v in [k3,l3,m3]]==[599011,87607137,13885516107]
    return k2,k3,l3,m3
def angles():
    for z in [(1,2,0),(2,1,0)]:
        a=[np.where((k==u).all(1))[0][0] for u in [(1,0,0),(1,1,0),z]]
        v=np.array(a+[v+61 for v in a])
        yield v,np.setdiff1d(np.arange(n),v)
def make():
    j,v,ri,rv=table()
    cam,H=map(np.stack,zip(*angles()))
    pointers={}
    rows={}
    for t,x in zip(['axis','Q','k2','k3','l3','m3','rv','v','j','ri','minus','plus','cam','hidden'],
        [axis,Q,*shells(),rv,v,j,ri,index3(k[:,None]-k),index3(k[:,None]+k),cam,H]):
        a=np.ascontiguousarray(x,dtype=np.int32 if x.dtype.kind in 'iu' else np.float64)
        rows[t]=a
    return rows
def data():
    return b''.join(v.tobytes() for v in make().values())
def gcc(src='test.c',fast=False):
    cc=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    compiler=[str(cc),'cc'] if cc.exists() else [os.environ.get('CC','cc')]
    td=tempfile.TemporaryDirectory(prefix='tirg_joint_',ignore_cleanup_errors=True)
    path=Path(td.name)/('jac.dll' if os.name=='nt' else 'jac.so')
    subprocess.run([*compiler,'-O3','-march=native','-fno-fast-math','-ffp-contract=off','-fPIC','-shared',
                    str(here/src),'-o',str(path),'-lm'],check=True)
    lib=ct.CDLL(str(path))
    def clean():
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(lib._handle)
        td.cleanup()
    return lib,clean
