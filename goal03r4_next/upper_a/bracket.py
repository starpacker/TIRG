"""Screening only. No physical draws."""
from probe import *
import rows,ctypes as ct,tempfile,os,subprocess
def compilefn():
    compiler=Path(tempfile.gettempdir())/"tirg22zig/ziglang/zig.exe"
    com=[str(compiler),"cc"] if compiler.is_file() else [os.environ.get("CC","cc")]
    holder=tempfile.TemporaryDirectory(prefix="tirg_res_pr_",ignore_cleanup_errors=True)
    path=Path(holder.name)/("pair.dll" if os.name=="nt" else "pair.so")
    subprocess.run([*com,"-O3","-ffp-contract=off","-fno-fast-math","-fPIC","-shared",str(here/"bracket.c"),"-o",str(path)],check=True)
    lib=ct.CDLL(str(path));fn=lib.bracket
    I,P=ct.c_int,ct.c_void_p
    fn.argtypes=[I,I,I,P,P,P,P,P];fn.restype=None
    return (lib,holder),fn
def make(fn,tau,pen,g=5.,D=.115,k=480,b=.13,T=.94,ng=70,ts=(.30,.55,.8)):
    rows.n=ng;rows.x0=T
    grid=rows.table()
    eta=np.exp(-.00096*k)
    par=np.array([tau,pen,g,D,eta,b,T],dtype=float)
    nodes=np.r_[-1.,-np.array(ts[::-1]),0.,ts,1.]
    sl=np.diff(fx(nodes))/np.diff(nodes**2)
    t=np.ascontiguousarray(np.column_stack([nodes[:-1],nodes[1:],sl,fx(nodes[1:])-sl*nodes[1:]**2]))
    def calc(data):
        x=np.ascontiguousarray(np.column_stack(data),dtype=np.float64)
        z=np.empty((len(x),4))
        fn(len(x),len(grid),len(t),x.ctypes.data,grid.ctypes.data,par.ctypes.data,t.ctypes.data,z.ctypes.data)
        return z
    return calc
def report(data,fn,detail=False):
    W=data[0]
    z=fn(data)
    w=W[:,None]*z
    s,m,f,g=w.T
    top=np.minimum(g,np.maximum.reduce([s,m,f]))
    mp=lambda x:round(np.mean(x)*1e6/1.2929,3)
    if detail:
        for x in (m,s,f):
            i=np.argmax(x)
            print('peak',i, *(round(y[i],4) for y in data),w[i])
    return [mp(m),mp(np.maximum(s,m)),mp(np.maximum(f,m)),mp(top),sum(m>=g),sum(f>=m),sum(s>=m)]
if __name__=='__main__':
    data=setup(4096)
    guard,fn=compilefn()
    for p in (1.,1.5,2.,2.5,3.):
        for tau in (.94,.98,1.02,1.06,1.10):
            print('static',tau,p,*report(data,make(fn,tau,p),tau==1.02))
