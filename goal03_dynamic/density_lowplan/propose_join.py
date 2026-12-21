"""Column reuse for the returned 2..5 source. Floating proposals, no certification."""
from coverage_src import *
import numpy as np
import zlib,time
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import cg,LinearOperator
N=9010
q=np.r_[c.q,np.zeros(132),500].astype(np.int64)
assert len(q)==256
g=np.array([list(x)for x in c.trans],dtype=np.uint8)
assert g.shape==(48,256) and all(g[:,255]==255)
identity=np.flatnonzero((g[:,:123]==np.arange(123)).all(axis=1))[0]
# Equal transformed multisets must have equal cube sums. Remaining candidates
# are compared using every sorted byte, so signature collisions are harmless.
power=((g.T.astype(np.int32)+1)**3)
power[255]=0
dtype=np.dtype([('h','V14'),('i','<u2'),('lo','<u8'),('hi','<i8')])
assert dtype.itemsize==s.jo.fmt.size
def rootweight(H):
    x=H.view('u1').reshape(-1,14)
    n=len(H)
    width=np.max(np.sum(x!=255,axis=1))
    x=x[:,:width]
    sig=np.zeros((n,48),np.int32)
    mul=np.ones(n,np.int32)
    rep=np.ones(n,np.int32)
    for j in range(width):
        sig+=power[x[:,j]]
        if j:
            rep=1+rep*((x[:,j]==x[:,j-1])&(x[:,j]!=255))
            mul*=rep
    stab=np.ones(n,np.int32)
    for k in range(48):
        if k==identity:continue
        ids=np.flatnonzero(sig[:,k]==sig[:,identity])
        h=x[ids]
        stab[ids]+=(np.sort(g[k,h],axis=1)==h).all(axis=1)
    assert not np.any(48%stab)
    rate=q[x]
    lam=np.sum(rate*(x!=255),axis=1)/500.
    w=mul*stab/48/np.prod(rate/500.,axis=1)
    return np.sqrt(np.divide(w,lam,out=np.zeros(n),where=lam>0))
def groups(data):
    out=[dict()for i in range(256)]
    for H,(l,u) in data.items():out[zlib.crc32(H)%256][H]=(l,u)
    return out
def matrix(work):
    data,trial=inputs()
    assert [h for h in trial]==s.selection()[1]
    bins=groups(data)
    check=s.read('density_overlap/checked')
    size=sum((work/str(i)).stat().st_size for i in range(256))
    assert size==check['source']['size']
    nn=size//dtype.itemsize+len(data)
    count=check['output_orbits']+1
    vals=np.empty(nn)
    cols=np.empty(nn,np.int32)
    ptr=np.empty(count+1,np.int32)
    ptr[0]=0
    d=np.zeros(N+2)
    diag=np.zeros(N+2)
    nz=nr=0
    t=time.perf_counter()
    for j in range(256):
        a=np.fromfile(work/str(j),dtype=dtype)
        v=(a['hi']*float(2**64)+a['lo'].astype(np.float64))/s.P
        hs=a['h']
        inds=a['i']
        # Rows in the returned source already occur in the original union.
        if bins[j]:
            hs=np.r_[hs,np.array([h.ljust(14,b'\xff')for h in bins[j]],dtype='V14')]
            inds=np.r_[inds,np.full(len(bins[j]),N+1,np.uint16)]
            v=np.r_[v,np.array([(l+u)/2e28 for l,u in bins[j].values()])]
        H,inv=np.unique(hs,return_inverse=True)
        inv=inv.ravel()
        weight=rootweight(H)
        if j%16==0:
            for h,w in zip(H[::500],weight[::500]):
                b=h.tobytes().rstrip(b'\xff')
                assert not b or abs(mass(b)**.5/w-1)<1e-13
        empty=weight[inv]==0
        if empty.any():
            assert all(h.tobytes()==b'\xff'*14 for h in hs[empty])
            np.add.at(d,inds[empty],v[empty])
        v*=weight[inv]
        order=np.argsort(inv,kind='stable')
        stop=nz+len(inv)
        vals[nz:stop]=v[order]
        cols[nz:stop]=inds[order]
        diag+=np.bincount(inds,weights=v*v,minlength=N+2)
        ptr[1+nr:1+nr+len(H)]=nz+np.cumsum(np.bincount(inv))
        nr+=len(H)
        nz=stop
        if j%32==0 or j==255:print('csr',j+1,nr,nz,int(time.perf_counter()-t),file=sys.stderr,flush=True)
    assert nr==count and nz==nn and np.all(diag>0)
    A=csr_matrix((vals,cols,ptr),shape=(nr,N+2),copy=False)
    assert np.shares_memory(vals,A.data) and np.shares_memory(cols,A.indices)
    return A,diag,d,np.array(list(trial.values()),dtype=np.float64)/float(s.U)

def solve(work):
    A,diag,d,x=matrix(work)
    R=diag[:N]**.5
    def gram(u):return A.T@(A@u)
    def normal(u):return gram(np.r_[u/R,0.,0.])[:N]/R
    eye=LinearOperator((N,N),matvec=normal,dtype=float)
    def solve_for(y):
        calls=[]
        t=time.perf_counter()
        sol,info=cg(eye,y/R,maxiter=85,rtol=1e-10,callback=lambda x:calls.append(0))
        print('cg',len(calls),info,time.perf_counter()-t,file=sys.stderr,flush=True)
        return sol/R
    def inspect(Z):return [float(Z@d),float((Z@gram(Z))**.5)]
    old=np.r_[x,1.,0.]
    z=old.copy();z[-1]=1.
    print('prior',inspect(old),inspect(z),file=sys.stderr,flush=True)
    z[:N]+=solve_for(-gram(z)[:N])
    v=np.r_[solve_for(d[:N]),0.,0.]
    c0,n0=inspect(z)
    dual,nn=inspect(v)
    print('minimizer',c0,n0,'dual',dual,nn,'normal',np.linalg.norm(gram(z)[:N]/R),file=sys.stderr,flush=True)
    energy=float(s.read('density_high/summary')['bands']['144']['energy'])
    rho=n0/(energy*.58**2-dual)**.5
    trial=z+rho*v
    for p in (0,rho,n0/(energy-dual)**.5, n0*n0/(14+c0)):
        print('multiplier',p,inspect(z+p*v),file=sys.stderr,flush=True)
    return [[h.hex(),str(round(x*s.U))]for h,x in zip(inputs()[1],trial[:N])]
if __name__=='__main__':print(json.dumps(solve(Path(sys.argv[1])),separators=(',',':')))
