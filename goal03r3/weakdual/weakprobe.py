"""Residual diagnostics, see design.md. No trajectories or physical proposals."""
import os,sys
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'duality'))
from odd import *
import time
n=len(T)
def herm(X,z):
    w=np.ones_like(X)
    H=[w,X]
    for i in range(2,5):
        H.append((X*H[-1]-z*H[-2])/i)
    return H
def pair(x,y,fn,Z):
    u,uy,log,G,Y,F,J=fn(x,y)
    H=fn(y,x)[5]
    yy=score(y)[:,:n]
    X,Xp=np.split(Z,2,1)
    za,zb=np.split(z,2)
    dX=Xp-X
    A=(gaussian(G,x,y)*np.exp(np.minimum(log,0)))[:,None]
    L1=(scalar((x-a*y)*h/v,H)-scalar((y-a*x)*h/v,F))[:,None]
    # E[lambda L1|x]=u_1(x). E[lambda(Y-X+L1)|x]=dX
    d0=lam*L1-X[:,1,None]
    d1=lam*(yy-X+L1)-dX
    u=herm(X,za);up=herm(Xp,zb);w=herm(yy,za)
    sx,cx=signed(y-x+h*G,F,u[1],u[0]+u[2])
    sy,cy=signed(x-y+h*Y,H,w[1],w[0]+w[2])
    odd=A*(sy-sx)-d1-dX
    even=A*(cy-cx)-X*d1-up[2]+u[2]
    sx,cx=signed(y-x+h*G,F,u[3],u[4])
    sy,cy=signed(x-y+h*Y,H,w[3],w[4])
    odd2=A*(sy-sx)-u[2]*(d1-d0)-u[4]*d0-up[3]+u[3]
    even2=A*(cy-cx)-u[3]*d1-up[4]+u[4]
    return np.stack((odd,even,odd2,even2),-1)

def gradient(x):
    triples=np.column_stack((i,j,122-k))
    M=np.zeros((123,123,n))
    for l in range(3):
        np.add.at(M,(122-triples[:,l],triples[:,(l+1)%3]),C[:,:n])
    ii,jj=np.where(M[:,:,1]!=0)
    ij=np.searchsorted(force.a,force.code(force.wave[ii]-force.wave[jj]))
    assert np.all(force.wave[ij]==force.wave[ii]-force.wave[jj])
    from scipy.sparse import csr_matrix
    raw=x[:,jj]*x[:,ij]
    M=M[ii,jj].reshape(-1)
    col=np.repeat(np.arange(len(ii)),n)
    row=(ii[:,None]*n+np.arange(n)).reshape(-1)
    ans=(csr_matrix((M,(row,col)),shape=(123*n,len(ii)))@raw.T).T.reshape(len(x),123,n)
    ans[:,61,:]+=D[:n]
    return ans
def probe(x,fn,Z):
    ux,_,_,G,_,F,_=fn(x,x)
    wt=np.exp(.5*(q[61]-1)*norm(x)-ux)
    N=G-q*x
    gu=gradient(x)
    V=F[:,:,None]-gu
    X=Z[:,:n]
    dX=Z[:,n:]-X
    M=(abs(x)**2-1/q)
    r=M@(q**3)/np.sqrt(2*(q**4).sum())
    t=M@(q**2)/np.sqrt(2*(q**2).sum())
    O=lam*h*np.real(np.einsum('ij,ijk->ik',N.conj(),V))
    E=lam*h*np.real(np.einsum('ijk,ijk->ik',gu.conj(),V))
    dZ=(z[n:]-z[:n])*.5
    P=[O,dX*r[:,None],dX*t[:,None],Z[:,1,None]*np.ones_like(X),X,dX,E-dZ+X*O,O*X,E-dZ]
    return wt,np.stack(P,-1)
def block(fn,rng,copies,batch):
    x=aux(rng,batch)/np.sqrt(q)
    Z=score(x)
    wt,B=probe(x,fn,Z)
    raw=[]
    for u in range(copies):
        e=np.sqrt(v)*aux(rng,batch)
        raw.append(.5*(pair(x,a*x+e,fn,Z)+pair(x,a*x-e,fn,Z)))
    V=np.stack(raw,-1)
    return wt,B,V
def report(w,B,V):
    w=w/w.sum()
    d=V.shape[-1]
    mean=V.mean(-1)
    M=np.einsum('b,bti->ti',w,mean)
    print('t',T)
    def standard(x):
        h=np.einsum('b,bt->t',w,x)
        return h,np.sqrt(np.einsum('b,bt->t',w*w,(x-h)**2))
    for ix in (0,1):
        for alpha in [0,1]:
            A=V[:,:,ix]+alpha*V[:,:,ix+2]
            W=(A.sum(-1)**2-(A**2).sum(-1))/(d*(d-1))
            s,e=standard(W)
            print('odd' if ix==0 else 'even','H3',alpha,'RMS^2 in 1e-8',s*1e8,'SE',e*1e8,'RMS x1e4',np.sqrt(s.clip(0))*1e4)
            if alpha:
                print('mean x1e4',(w@A.mean(-1))*1e4)
                den=np.sqrt(np.einsum('b,bti->ti',w,B**2))
                cv=np.einsum('b,bti,bti->ti',w,B,A.mean(-1)[:,:,None]*np.ones_like(B))
                print('probe effects x1e4',(cv/(den+1e-50)).T*1e4)
                print('multipliers',(cv/(den**2+1e-50)).T)
def run(m,d,seed):
    rng=np.random.default_rng(seed);tmp,fn=force.prepare()
    start=time.time()
    data=[block(fn,rng,d,64) for _ in range(m)]
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(fn.library._handle)
    tmp.cleanup()
    print('seed blocks copies runtime',seed,m,d,time.time()-start)
    np.set_printoptions(precision=3,suppress=True,linewidth=140)
    report(*(np.concatenate(x) for x in zip(*data)))
if __name__=='__main__':run(*map(int,sys.argv[1:]))
