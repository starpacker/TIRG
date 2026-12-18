"""Fixed static scalar m(X) and a local Fourier operator bound. No evolution."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import numpy as np
import sys,time,ctypes
root=Path(__file__).resolve().parents[1]
here=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'weakdual'))
from fixed import force,aux,q,a,K,norm
assert np.array_equal(K,force.K)
L=(1-a)/.001-K-1
dmat=np.diag(L)
diff=force.tables[2]
hs=np.sqrt(.0005)
def release(tmp,fn):
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(fn.library._handle)
    tmp.cleanup()
def simple(x,fn):
    ux,_,_,G,*_=fn(x,x)
    y=(ux*24)**.25
    m=np.sqrt(norm(((1-a)/.001)*x-G))
    return m,y
def poly(m,y,t,n=None):
    if n is None:n=.709+1.447*y*y/2
    return hs*(m+t*(n+t*(.871*y/2+.582*t/6)))
def detail(x,fn):
    y2=fn(x,x,True)[-1]
    out=[]
    for z in y2:
        D=(dmat-.5*z[diff])/np.sqrt(q)
        out.append(np.linalg.svd(D,compute_uv=False)[0])
    return np.array(out)
def pilot(N=131072):
    from scipy.special import ndtr,ndtri
    tmp,fn=force.prepare()
    rng=np.random.Generator(np.random.PCG64DXSM(13058631003))
    t=np.array([0,.5,1,1.5,2,2.5,3,4,5])[None,:]
    values=[]
    nodes=[]
    tic=time.perf_counter()
    for _ in range(N//256):
        x=aux(rng,256)/np.sqrt(q)
        m,y=simple(x,fn)
        values.append(poly(m[:,None],y[:,None],t))
        nodes.append(x)
    print('simple',time.perf_counter()-tic)
    rows=np.vstack(values)
    pick=np.unique(np.argpartition(-rows,256,axis=0)[:256])
    z=np.vstack(nodes)[pick]
    z=np.concatenate((z,z[:(-len(z))%8]))
    m,y=simple(z,fn)
    a0=detail(z,fn)
    print('detail for',len(z),time.perf_counter()-tic)
    upper=poly(m[:,None],y[:,None],t,a0[:,None])
    print('operator ratio',np.quantile(a0/(.709+1.447*y*y/2),[0,.25,.5,.75,1]))
    for i in [0,3,15,63,127]:
        print('rank',i+1, 'radii',t.ravel())
        print('old max',np.sort(rows,axis=0)[-1-i])
        print('new max',np.sort(upper,axis=0)[-1-i])
        print('rest',np.sort(np.delete(rows,pick,axis=0),axis=0)[-1])
    release(tmp,fn)
if __name__=='__main__':pilot()
