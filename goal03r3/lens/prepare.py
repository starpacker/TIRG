"""Assemble candidate Wick arrays for a static 64-time certificate."""
import os,sys,time
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[name]='1'
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'duality'))
from odd import *
import poly,calibrate,budget
def arrays():
    idx,cut,pairs,Wick,ms,fac,obs,W=poly.settings()
    corr=calibrate.learn(idx)
    A,B=poly.mom.matrix(4)[1:]
    U=A+.02*B
    U.setdiag(0.)
    from scipy.sparse import diags
    A=diags(1-lam+lam*fac)+diags(lam*h*fac)@U
    for j in range(1,65):
        W[j]=A.T@W[j-1]+corr@W[j-1,obs]
        if j==16:W[j]-=W[0]
    X=W[:,:,0].T.copy()
    print('degree classes and orbit lengths')
    d=np.array([len(p) for p in idx])
    for i in range(5):
        use=(d==i)
        z=np.linalg.norm(X[use]*np.sqrt(ms[use,None]),axis=1)
        u=np.argsort(-z)
        n=np.diff(cut)[use]
        print(i,len(z),n.sum(),'Wick RMS',np.linalg.norm(z))
        print([(k,round(np.linalg.norm(z[u[k:]])*1.e6,5),n[u[:k]].sum()) for k in (10,50,100,150,200,300)])
    # decompose y_t = LO_t P + Z_t
    Z=X[:,:64].copy()
    LO=Z[obs[0]].copy()
    Z[obs[0]]=0
    lin=X[:,:64]-X[:,1:]+lam*(fac[:,None]-1)*Z
    lin[:,15]-=X[:,0]
    for j,H in enumerate([Z,lin,fac[:,None]*Z]):
        S=np.linalg.svd(H*np.sqrt(ms[:,None]),compute_uv=False)
        print('gamma singular',j,S[:14])
    w,y=budget.controls()
    print('weighted norm LO',np.sqrt(w@LO**2))
    return dict(cut=cut,pairs=pairs,obs=obs,wick=Wick,d=d,scale=ms,W=X,Z=Z,linear=lin,shift=fac[:,None]*Z,LO=LO,weight=w)
if __name__=='__main__':
    pack=arrays()
    np.savez_compressed(base/'forms.npz',**pack)
