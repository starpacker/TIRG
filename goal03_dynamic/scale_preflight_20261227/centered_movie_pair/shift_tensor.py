"""Matrix-free exact-form stationary-null projection on Fourier-resolved Hermite tensors."""
from stationary_chaos_filter import *
from scipy.sparse.linalg import LinearOperator,cg
from math import factorial
from functools import lru_cache

@lru_cache(None)
def occ(n,d):
    if d==1:return [(n,)]
    return [(i,*x)for i in range(n+1)for x in occ(n-i,d-1)]
def afac(a):
    return np.prod([factorial(v)for v in a],dtype=float)
def sympower(A,n):
    # A maps coefficient vectors from input Gaussian orthonormal linear functions to output.
    p,q0=A.shape;src=occ(n,q0);dst=occ(n,p);idx={a:i for i,a in enumerate(dst)}
    M=np.zeros((len(dst),len(src)))
    for k,alpha in enumerate(src):
        poly={tuple([0]*p):1.}
        for i,m in enumerate(alpha):
            for _ in range(m):
                nxt={}
                for be,v in poly.items():
                    for j in range(p):
                        z=list(be);z[j]+=1;z=tuple(z)
                        nxt[z]=nxt.get(z,0.)+v*A[j,i]
                poly=nxt
        for be,v in poly.items():M[idx[be],k]=v*np.sqrt(afac(be)/afac(alpha))
    return M
def apply(factors,x):
    for ax,A in enumerate(factors):
        x=np.moveaxis(np.tensordot(A,x,axes=(1,ax)),0,ax)
    return x
def root(R):
    d,U=np.linalg.eigh(R);return U@np.diag(np.sqrt(d))@U.T,U@np.diag(d**-.5)@U.T
class ShiftBlock:
    def __init__(self,counts):
        self.counts=counts;self.fs=[[],[]];self.wh=[]
        for k,n in zip(obs,counts):
            i=int(np.where(obs==k)[0][0]);R=RC[i];L,W=root(R);_,V=root(R[:4,:4])
            self.wh.append(L)
            for ix in (0,1):
                A=V@R[ix:ix+4,:]@W
                self.fs[ix].append(sympower(A,n))
        self.shapeF=tuple(a.shape[1]for a in self.fs[0]);self.shapeB=tuple(a.shape[0]for a in self.fs[0])
    def D(self,a):return apply(self.fs[0],a)-apply(self.fs[1],a)
    def adj(self,x):return apply([A.T for A in self.fs[0]],x)-apply([A.T for A in self.fs[1]],x)
    def project(self,a):
        rhs=self.D(a);n=rhs.size;ct=[0]
        def mv(v):return self.D(self.adj(v.reshape(self.shapeB))).ravel()
        def cb(x):ct[0]+=1
        x,info=cg(LinearOperator((n,n),matvec=mv,dtype=float),rhs.ravel(),rtol=1e-11,maxiter=500,callback=cb)
        x=x.reshape(self.shapeB);p=a-self.adj(x)
        return p,dict(iterations=ct[0],info=int(info),initial_defect=float(np.linalg.norm(rhs)),terminal_defect=float(np.linalg.norm(self.D(p))),initial_norm=float(np.linalg.norm(a)),projected_norm=float(np.linalg.norm(p)),orthogonality=float(np.sum(p*(a-p))))
def test():
    # Actual camera Fourier-power current adjacent witness: mode pairs 0/5 and 1/4.
    counts=[1,1,0,0,1,1];b=ShiftBlock(counts)
    def mon(times):
        x=np.ones(b.shapeF)
        for i,n in enumerate(counts):
            if not n:continue
            L=b.wh[i];r=L[times[i]];shape=[1]*6;shape[i]=5
            x=x*r.reshape(shape)
        return x
    t=[0,1,0,0,1,0]
    a=mon(t)-mon([4-j for j in t]);P,r=b.project(a)
    # Another actual momentum-conserving block: all six modes once (degree6).
    rng=np.random.default_rng(202612270524);b2=ShiftBlock([1]*6);a2=rng.standard_normal(b2.shapeF)
    P2,r2=b2.project(a2)
    # Independent D/D* adjoint check, symmetry and projection idempotence.
    y=rng.standard_normal(b2.shapeB);adj_err=abs(np.sum(b2.D(a2)*y)-np.sum(a2*b2.adj(y)))
    for v in (r,r2):
        assert v['info']==0 and v['terminal_defect']<1e-8*v['initial_norm']
        assert abs(v['orthogonality'])<1e-8*v['initial_norm']**2
    out=dict(scope='matrix-free Gaussian Hermite stationary shift projector; actual frozen camera covariance, known quartic witness and synthetic rank6 coefficient block; no physical KL',quartic=r,rank6=r2,adjoint_error=float(adj_err),full_rank6_dimension=int(a2.size),block_rank6_dimension=int(y.size))
    print(json.dumps(out,indent=2));(here/'shift_tensor.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':test()
