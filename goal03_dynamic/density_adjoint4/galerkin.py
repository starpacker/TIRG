"""Density Galerkin trial on all nonconstant invariant Hermite orbits through degree 4."""
import math,sys,json
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_patch'))
import staged_transfer as st
from staged_transfer import c,np
from collections import Counter
from math import prod,sqrt
from scipy.sparse import csc_matrix
from scipy.linalg import solve
def load():
    mat=st.Matrix()
    keys=mat.cols
    assert [sum(len(t)==d for t in keys)for d in range(6)]==[1,1,10,54,782,10745]
    L=csc_matrix((np.asarray([v/c.B for v in mat.table])[mat.codes],mat.inds,mat.ptr),shape=(len(keys),len(keys)-1))
    U=keys[:848]
    W=np.asarray([sqrt(c.mul(h)*500**len(h)/(c.orbit(h)*prod(c.q[i]for i in h)))for h in keys])
    rates=np.asarray([c.rate(h)/500 for h in keys])
    assert W[0]==1 and rates[0]==0
    t=(L[:848,:].T.multiply(W[:848]).multiply((1/W[1:])[:,None])).tocsr()
    return keys,W,rates,t
def low(keys,W,rates,B,trial=None):
    if trial is None:
        A=B[:847].toarray()
        y=solve(A[:,1:],-A[:,0])
        g=np.r_[1.,y]
    else:
        assert list(trial)==keys[:848]
        g=np.asarray([trial[H] for H in keys[:848]])
    assert g[0]==1 and len(g)==848
    R=np.r_[0.,B@g]
    result={}
    for d in range(1,6):
        idx=[i for i,t in enumerate(keys)if len(t)==d]
        sq=R[idx]**2
        row=dict(count=len(idx),sum2=float(np.sum(sq)),negative2=float(np.sum(sq/rates[idx])))
        if d<5:
            row.update(mass2=float(np.sum(g[idx]**2)),energy=float(np.sum(g[idx]**2*rates[idx])))
        result[str(d)]=row
    # Divided coefficients, so <g,:Y_H:>=a[H] / prod(q).
    a={H:float(y*c.mul(H)/(c.orbit(H)*w)) for H,y,w in zip(keys,g,W)}
    return result,a,g,R
if __name__=='__main__':
    keys,W,rates,B=load()
    stats,a,g,R=low(keys,W,rates,B)
    print(json.dumps(stats,indent=1))
    print('basis',B.shape,B.nnz,flush=True)
