"""Finite-time joint stationary prices. Run from the repo root after nodes.py."""
import os,sys,ctypes as ct
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import numpy as np
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'goal03r21'))
import sup
dest=Path(os.getenv('TEMP','/tmp'))
library=ct.CDLL(str(dest/('bound22a.dll' if os.name=='nt' else 'bound22a.so')))
P=ct.c_void_p
fn=library.solve
fn.argtypes=P,ct.c_int,ct.c_double,ct.c_int,ct.c_int,ct.c_double,P
fn.restype=None
def values(X,t,sharp=None):
    t=min(6.,t)
    V=sup.arrays(X,t,2) if t else sup.arrays(X,0,0)
    Y=X+1.e-6
    M=Y[:,19:28].reshape(-1,3,3)
    coef=np.array([.00105006,.00125120,.00355730])/.00585856
    def lp(M):return ((M**(8./3))@coef)**(3./8)
    x=(M[:,:,0]**8@np.array([.010521,.079245,.155744]))**.125
    D=lp(M[:,:,1]+.026*M[:,:,0])
    G=lp(M[:,:,2]+.026/np.sqrt(2*np.array([11.974,20.974,47.974])))
    z=Y[:,28]
    H=.04+.469*z
    if sharp is not None:
        c1,c2,c3=sharp[:,:3].T+1.e-6
        z=np.minimum(c1,z)
        G=np.minimum(G,c2)
        H=np.minimum(c3,.04+.469*z)
    Dt=D+t*(G+t*(H/2+.0202*t))
    Gt=G+t*(H+.0606*t)
    return np.ascontiguousarray(np.column_stack((V[:,1],V[:,5],V[:,8:10],V[:,2:5],Dt,Gt,z+.258*t,x+.101*t,np.full(len(x),t),X[:,16:19]-1.e-6,sharp[:,3]+1.e-6 if sharp is not None and sharp.shape[1]>3 else 100*G,t*(H+.0606*t))))
def solve(U,a,far,depth,cutoff=np.inf):
    assert U.flags.c_contiguous and U.shape[1]==17 and U.dtype==np.float64
    y=np.empty(len(U))
    fn(U.ctypes.data,len(U),a,far,depth,cutoff,y.ctypes.data)
    return y
def test():
    import time
    seed=int((home/'seed.txt').read_text().strip(),16)
    folder=dest/('tirg22_'+str(seed)[:18])
    X=np.vstack([np.load(f) for f in sorted(folder.glob('????.npy'))[:4]])
    for t in [0,.125,1,2,4,6,7]:
        U=values(X,t)
        for dep in ([2,5,8,11] if t==0 else [2,4]):
            a=time.perf_counter()
            y=solve(U,1,t>6,dep)
            print('t,depth,mean,max,quantiles,time',t,dep,y.mean(),y.max(),np.quantile(y,[.5,.99]),time.perf_counter()-a,flush=True)
if __name__=='__main__':test()
