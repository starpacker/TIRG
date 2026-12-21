"""Stationary power circulation in the three visible modes. Low-degree finite-drive screen."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_patch'))
import staged_transfer as st
from staged_transfer import c,np,F,json,Counter
from math import prod,sqrt
from itertools import combinations
from functools import cache
modes=dict(a=(1,0,0),d=(1,1,0),c=(1,2,0),e=(2,1,0))
pairs=['ac','ad','dc','ae','de']
def words(name):
    i,j=[c.id0[modes[h]] for h in name]
    return bytes([i,122-i,j,122-j])
def source(name,unweighted=False):
    H=words(name)
    i,j=H[0],H[2]
    num=Counter()
    for p,x in enumerate(H):
        scale=1 if unweighted else (-c.q[j] if p<2 else c.q[i])
        R=H[:p]+H[p+1:]
        for b in range(4):
            for I in combinations(range(3),b):
                C=bytes(R[t]for t in I)
                A=c.without(R,I)
                for r in range(4-b):
                    for U,v in c.vertex(x,C,r):
                        if v:num[c.canon(A+U)]+=scale*v
    if unweighted:return {h:n for h,n in num.items() if n}
    return {h:F(2*n,c.B*(c.q[i]+c.q[j])) for h,n in num.items() if n}
@cache
def basis():
    mat=st.Matrix()
    H=mat.cols
    W=np.array([sqrt(c.mul(h)*500**len(h)/(c.orbit(h)*prod(c.q[i]for i in h))) for h in H])
    rates=np.array([c.rate(h)/500 for h in H])
    tab=np.array([x/c.B for x in mat.table])
    X=st.r.csc_matrix((tab[mat.codes],mat.inds,mat.ptr),shape=(len(H),len(H)-1))
    return H,W,rates,X
@cache
def vectors(maxdegree):
    h,w,q,X=basis()
    n=sum(len(k)<=maxdegree for k in h)
    K=X[:n,:n-1]
    A=(-K[1:]).multiply(w[1:n,None]).multiply((1/(q[1:n]*w[1:n]))[None,:]).tocsr()
    C=K[0,:].toarray().ravel()/(q[1:n]*w[1:n])
    v,info=st.r.gmres(A.T,C,rtol=1e-13,atol=0.,restart=25,maxiter=10)
    assert info==0
    return np.r_[1.,v],A
def pilot(name):
    H,w,q,X=basis()
    a=source(name)
    b=np.array([float(a.get(h,0))*z*1e6 for h,z in zip(H,w)])
    out={}
    for d in (3,4,5):
        v,A=vectors(d);n=len(v)
        by=[float(sum(x*y for x,y,h in zip(v,b,H) if len(h)==j)) for j in range(d+1)]
        out[str(d)]=dict(center=float(v@b[:n]),by=by,sigma=float(np.linalg.norm(v[1:])))
    y,info=st.r.gmres(A,b[1:],rtol=1e-13,atol=0.,restart=25,maxiter=10);assert info==0
    r=1./(w[1:]*q[1:])
    out['check']=float(b[0]+X[0,:].toarray().ravel()@(r*y))
    lift=st.r.high({h:round(x*st.grid) for h,x in zip(H[1:],r*y)})
    out['lazy_lift']={str(k):float(z)for k,z in lift.items()}
    out['six_terms']=sum(len(h)==6 for h in a)
    out['six_nega']=sqrt(sum(1e12*float(z*z)*c.mul(h)*500**7/(c.orbit(h)*prod(c.q[i]for i in h)*c.rate(h)) for h,z in a.items()if len(h)==6))
    return out
if __name__=='__main__':
    for p in (sys.argv[1:] or pairs):
        print(p,json.dumps(pilot(p)),flush=True)
