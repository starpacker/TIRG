"""Research263 invariant Wick coordinates, used only to choose a trial."""
from odd import *
import tempfile,ctypes as ct,subprocess,itertools as it
from scipy.sparse import csr_matrix
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parents[1]/'research263'))
import mom
def settings():
    idx,A,B=mom.matrix(4)
    assert np.array_equal(force.wave,np.array(mom.P))
    assert np.max(abs(q-mom.q))<1e-10
    n=len(idx)
    d=np.empty(n,int)
    cut=[0];pairs=[];norms=[]
    Wick=np.eye(n)
    def sub(p):return idx[mom.orb(tuple(p))]
    for p,l in idx.items():
        d[l]=len(p)
        orbit=np.unique(np.sort(mom.act[:,p],axis=1),axis=0)
        if not p:orbit=np.empty((1,0),int)
        pad=np.pad(orbit,((0,0),(0,4-len(p))),constant_values=123)
        pairs.extend(pad[:,0::2]*124+pad[:,1::2])
        cut.append(len(pairs))
        norms.append(mom.math.prod(mom.math.factorial(p.count(i)) for i in set(p))/len(pad)/mom.math.prod(q[r] for r in p))
        for u,v in it.combinations(range(len(p)),2):
            if p[u]+p[v]!=122:continue
            h1=1/q[p[u]]
            r=tuple(x for j,x in enumerate(p) if j!=u and j!=v)
            Wick[l,sub(r)]-=h1
            if len(r)==2 and r[0]+r[1]==122:Wick[l,0]+=.5*h1/q[r[0]]
    # Continuous polynomial basis supplies weights only. The one-step OU
    # proxy is reversible for gamma and has damping a.
    factor=np.array([np.prod(a[list(p)]) for p in idx])
    rate=np.array([sum(q[i] for i in p) for p in idx])
    cols=A+.02*B
    cols.setdiag(0.)
    from scipy.sparse import diags
    proxy=diags((1-lam)+lam*factor)+diags(lam*h*factor)@cols
    obs=[sub((i,122-i)) for i in [mom.H[(1,j,0)] for j in range(3)]]
    units=np.eye(n)[obs].T
    V=[units]
    for j in range(64):V.append(proxy.T@V[-1])
    V=np.stack(V)
    W=np.stack([V[t]-(V[t-16] if t>=16 else 0) for t in range(65)])
    return idx,np.array(cut,np.int32),np.array(pairs,np.int32),Wick,np.array(norms),factor,obs,W
def prepare():
    tmp=tempfile.TemporaryDirectory(prefix='dual_',ignore_cleanup_errors=True)
    path=Path(tmp.name)/('polys.dll' if os.name=='nt' else 'polys.so')
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cmd=[str(zig),'cc'] if zig.is_file() else [os.environ.get('CC','cc')]
    subprocess.run([*cmd,'-O3','-ffp-contract=off','-fPIC','-shared',str(root/'field.c'),'-o',str(path)],check=True)
    lib=ct.CDLL(str(path));fn=lib.polys
    I,P=ct.c_int,ct.c_void_p
    fn.argtypes=[I,P,P,P,I,P];fn.restype=None
    idx,cut,pairs,Wick,ms,factor,obs,W=settings()
    T=csr_matrix(Wick)
    def basis(x):
        A=np.ascontiguousarray(np.column_stack((x,np.ones(len(x)))),dtype=np.complex128)
        V=np.empty((len(A),len(idx)))
        fn(len(A),A.ctypes.data,cut.ctypes.data,pairs.ctypes.data,len(idx),V.ctypes.data)
        return (T@V.T).T
    def power(x):
        return np.array([norm(x[:,K==r])/(K==r).sum()-1/(r+q[61]) for r in (9,18,45)]).T
    return tmp,basis,power,idx,ms,factor,obs,W
if __name__=='__main__':
    rng=np.random.default_rng(8922)
    tmp,f,op,idx,ms,fac,obs,W=prepare()
    x=aux(rng,256)/np.sqrt(q)
    X=f(x)
    assert np.max(abs(X[:,obs]-op(x)))<1e-12
    print('obs',obs,'RMS power gamma',ms[obs]**.5)
    for k in range(5):
        mask=np.array([len(p)==k for p in idx])
        print(k,'rms',np.sqrt((W[64,mask]**2*ms[mask,None]).sum(0)))
    print('proxy differences gamma',W[64,0])
    print('max standardized mean',abs(X[:,1:].mean(0)/ms[1:]**.5).max())
