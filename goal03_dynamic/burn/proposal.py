"""Recreate a possible coefficient table in stdout. No floating eigenvalues are used in verification."""
from fractions import Fraction as F
import json
import numpy as np
n=3
m=46
pairs={k:[(i,k-i)for i in range(-n,n+1) if abs(k-i)<=n]for k in range(-2*n,2*n+1)}
labels={}; idx=[]; vals=[]; slices={}
for k,L in pairs.items():
    a=len(vals)
    for i,j in L:
        for u,v in L:
            key=min((tuple(sorted((i*sg,-u*sg))),tuple(sorted((j*sg,-v*sg)))) for sg in (1,-1))
            idx.append(labels.setdefault(key,len(labels)))
            vals.append(m-i*u)
    slices[k]=slice(a,len(vals))
idx=np.array(idx);vals=np.array(vals,dtype=float)
cnt=np.bincount(idx)
def project(x):
    return x+((np.bincount(idx,vals-x))/cnt)[idx]
def cone(x,d=1e-7):
    y=np.empty_like(x)
    for k,L in pairs.items():
        w,V=np.linalg.eigh(x[slices[k]].reshape(len(L),len(L)))
        y[slices[k]]=((V*np.maximum(w,d))@V.T).ravel()
    return y
def test(y):
    return np.min([np.linalg.eigvalsh(y[slices[k]].reshape(len(L),len(L)))[0] for k,L in pairs.items()])
def generate():
    x=vals.copy()
    for i in range(5000):
        y=project(x)
        z=cone(2*y-x)
        if test(y)>1e-8:break
        x+=z-y
    else:raise RuntimeError('Use the saved table')
    den=10**11
    ys=np.rint(den*y).astype(np.int64)
    # Impose sign reversal and transpose, then enforce all group sums exactly.
    A={k:ys[slices[k]].reshape(len(L),len(L)) for k,L in pairs.items()}
    B={k:A[k]+A[k].T+A[-k][::-1,::-1]+A[-k].T[::-1,::-1] for k in pairs}
    raw=np.concatenate([b.ravel() for b in B.values()])
    L=4*den
    v=[F(int(i),L) for i in raw]
    for r in range(len(labels)):
        at=np.where(idx==r)[0]
        adj=sum(int(vals[i])-v[i] for i in at)/len(at)
        for i in at:v[i]+=adj
    blocks={}
    for k in range(7):
        b=v[slices[k]]
        d=7-k
        blocks[str(k)]=[[str(x) for x in b[i*d:(i+1)*d]] for i in range(d)]
    return blocks
if __name__=='__main__':print(json.dumps(generate(),indent=1))
