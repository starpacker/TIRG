"""Two-point conditional support. CLI uses design centers only."""
from probe import *
import rows,ctypes as ct,tempfile,os,subprocess
def compilefn():
    compiler=Path(tempfile.gettempdir())/"tirg22zig/ziglang/zig.exe"
    com=[str(compiler),"cc"] if compiler.is_file() else [os.environ.get("CC","cc")]
    holder=tempfile.TemporaryDirectory(prefix="tirg_res_pr_",ignore_cleanup_errors=True)
    path=Path(holder.name)/("pair.dll" if os.name=="nt" else "pair.so")
    subprocess.run([*com,"-O3","-ffp-contract=off","-fno-fast-math","-fPIC","-shared",str(here/"project.c"),"-o",str(path)],check=True)
    lib=ct.CDLL(str(path));fn=lib.project
    I,P=ct.c_int,ct.c_void_p
    fn.argtypes=[I,I,I,I,P,P,P,P,P,P];fn.restype=None
    return (lib,holder),fn
def make(fn,tau,pen,g=5.,D=.12,k=480,b=.09,T=.94,ng=38,ts=(.15,.25,.35,.45,.6,.8),C=.5):
    rows.n=ng;rows.x0=T
    grid=rows.table()
    grid[-1,1]=T
    q=np.linspace(T,2.5,251)
    u=q-1-np.log(q)
    grid=np.vstack((grid,np.column_stack([q[:-1],q[1:],u[:-1],u[1:],u[:-1],u[1:]])))
    eta=np.exp(-.00096*k)
    par=np.array([tau,pen,g,D,T,C])
    nodes=np.r_[-1.,-np.array(ts[::-1]),0.,ts,1.]
    sl=np.diff(fx(nodes))/np.diff(nodes**2)
    t=np.ascontiguousarray(np.column_stack([nodes[:-1],nodes[1:],sl,fx(nodes[1:])-sl*nodes[1:]**2]))
    a=np.array([b,.14,.23,.36,.6,1.,2.,4.]);assert np.min(np.diff(a))>0
    q=np.sqrt(1/a)
    h=np.ascontiguousarray(np.column_stack([2*np.sqrt(eta)*q,1/a,np.r_[2*np.sqrt(eta)/(q[1:]+q[:-1]),1e10]]))
    def calc(data):
        x=np.ascontiguousarray(np.column_stack(data),dtype=np.float64)
        z=np.empty((len(x),4))
        assert x[:,1].min()>0. and abs(x[:,2]).max()<.999
        fn(len(x),len(grid),len(t),len(h),x.ctypes.data,grid.ctypes.data,par.ctypes.data,t.ctypes.data,h.ctypes.data,z.ctypes.data)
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
    for p in (1.5,1.7,2.):
        for tau in (.85,.89,.93,.97,1.01):
            print('static',tau,p,*report(data,make(fn,tau,p),tau==1.02))
