"""Wick inverse Galerkin trial and comparative diagnostics. See design.md."""
from weakprobe import *
import odd
from functools import lru_cache
I,J,P,L,R=force.tables[1].T
good=(L>=0)
I,J,L,R=[v[good] for v in (I,J,L,R)]
one=I!=J
I,J,L,R=np.r_[I,J[one]],np.r_[J,I[one]],np.r_[L,L[one]],np.r_[R,R[one]]
I,J,L,R=[w.astype(int) for w in (I,J,L,R)]
Z=122-L
ix=np.zeros((123,123),int)-1
ix[I,J]=np.arange(len(I))
assert min(ix[J,Z])>=0 and min(ix[Z,I])>=0
def sym(w):
    return (w+w[ix[J,Z]]+w[ix[Z,I]])/3
def contract(W):
    return (3/q[I]*(L==61))@W
def mean0(w):
    return ((L==61)/q[I])@w
def coeffs(damp=.83,p=.94,t=T):
    f=.01*R
    launch=sym(f*h*q[L]*a[I]*a[J])*p
    c=mean0(f)
    d0=1-p*(1-a[61])
    d=1-p*(1-a[I]*a[J]*a[L])
    W=[np.zeros_like(launch)]
    A=[0.]
    for j in range(max(t)+1):
        V=f-3*W[-1]
        b=c-A[-1]
        m=np.bincount(J,weights=V/q[I],minlength=123)
        d3=b/6+sym(m[J])
        d1=m@(1/q)
        W.append(d*W[-1]+launch+p*h*damp*d3)
        A.append(A[-1]*d0+p*h*q[61]*c+p*h*damp*d1)
    X=np.r_[t,t+1]
    W,A=np.stack(W).T[:,X],np.array(A)[X]
    D=A-contract(W)
    var=A**2/q[61]+(6/(q[I]*q[J]*q[L]))@(W*W)
    return W,D,var,A
def shorten(W):
    triples=np.sort(np.column_stack((I,J,Z)),axis=1)
    ids,inverse=np.unique(triples,axis=0,return_inverse=True)
    M=np.zeros((len(ids),W.shape[1]))
    np.add.at(M,inverse,W)
    return (*ids.T,M)
class Trial:
    def __init__(self,damp=.83,p=.94,t=T):
        self.W,self.D,self.z,self.A=coeffs(damp,p,t)
        self.i,self.j,self.k,self.C=shorten(self.W)
        self.n=len(t)
        self.t=t
        self.L=contract(self.W)/3
        self.lap=3*(L==61).astype(float)@self.W
    def score(self,x,y=False):
        w=self.n if y else 2*self.n
        return (x[:,self.i]*x[:,self.j]*x[:,self.k]).real@self.C[:,:w]+x[:,61,None].real*self.D[:w]
    def derivative(self,x,r):
        i,j,k=self.i,self.j,self.k
        return (r[:,i]*x[:,j]*x[:,k]+x[:,i]*r[:,j]*x[:,k]+x[:,i]*x[:,j]*r[:,k]).real@self.C[:,:self.n]+r[:,61,None].real*self.D[:self.n]
    def control(self,x,X):
        return ((x[:,self.i]*x[:,self.j]*x[:,self.k]).real@((a[self.i]*a[self.j]*a[self.k]-1)[:,None]*self.C[:,:self.n])
            +x[:,61,None].real*((a[61]-1)*self.D[:self.n]+a[61]*2*h*self.lap[:self.n]))
    def pair(self,x,y,fn,Z,c0):
        u,uy,log,G,Y,F,J=fn(x,y)
        H=fn(y,x)[5]
        yy=self.score(y,True)
        X,Xp=np.split(Z,2,1)
        za,zb=np.split(self.z,2)
        dX=Xp-X
        A=(gaussian(G,x,y)*np.exp(np.minimum(log,0)))[:,None]
        L1=(scalar((x-a*y)*h/v,H)-scalar((y-a*x)*h/v,F))[:,None]
        d0=lam*L1-X[:,1,None]*0 # actual score1 below
        d0-=c0[0]
        d1=lam*(yy-X-c0[1])+d0
        u=herm(X,za);up=herm(Xp,zb);w=herm(yy,za)
        sx,cx=signed(y-x+h*G,F,u[1]+u[3],u[0]+u[2]+u[4])
        sy,cy=signed(x-y+h*Y,H,w[1]+w[3],w[0]+w[2]+w[4])
        e=y-a*x
        N=G-q*x
        f=.5*(scalar(e,F)*scalar(e,N)-2*h*scalar(F,N))
        t=.5*(self.derivative(x,e)*scalar(e,N)[:,None]-2*h*self.derivative(x,N))
        d1+=lam*(f[:,None]-t)
        odd=A*(sy-sx)-(1+u[2])*d1-u[4]*d0-up[3]+u[3]-dX
        even=A*(cy-cx)-(X+u[3])*d1-up[4]+u[4]-up[2]+u[2]
        return np.stack((odd,even),-1)
def collect(trial,fn,rng,copies,batch):
    x=aux(rng,batch)/np.sqrt(q)
    Z=trial.score(x)
    ux=fn(x,x)[0]
    w=np.exp(.5*(q[61]-1)*norm(x)-ux)
    c0=score(x)[:,1,None],trial.control(x,Z)
    raw=[]
    for u in range(copies):
        e=np.sqrt(v)*aux(rng,batch)
        raw.append(.5*(trial.pair(x,a*x+e,fn,Z,c0)+trial.pair(x,a*x-e,fn,Z,c0)))
    V=np.stack(raw,-1)
    return w,Z,V
def report(trial,w,X,V):
    w=w/w.sum()
    d=V.shape[-1]
    print('t',trial.t,'gamma rms',trial.z[:trial.n]**.5)
    print('pi rms',np.sqrt(w@X[:,:trial.n]**2))
    for ix in (0,1):
        K=V[:,:,ix]
        W=(K.sum(-1)**2-(K**2).sum(-1))/(d*(d-1))
        m=w@W
        s=np.sqrt(w**2@((W-m)**2))
        print('odd' if ix==0 else 'even','mean x1e4',1e4*(w@K.mean(-1)))
        print('RMS^2 x1e8',m*1e8,'SE',s*1e8,'RMS x1e4',1e4*np.sqrt(np.maximum(m,0)))
        print('single rms x1e4',np.sqrt(w@(K**2).mean(-1))*1e4)
def run(m,d,seed,damp,trial=None):
    if trial is None:trial=Trial(damp)
    rng=np.random.default_rng(seed);tmp,fn=force.prepare()
    check=Trial(0.)
    x=aux(np.random.default_rng(166523),64)/np.sqrt(q)
    print('baseline error',abs(score(x)-check.score(x)).max(),abs(check.z-z).max(),abs(lam*check.control(x,score(x))+score(x)[:,1,None]-np.diff(np.stack(np.split(score(x),2,1)),axis=0)).max())
    start=time.time()
    data=[collect(trial,fn,rng,d,64) for _ in range(m)]
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(fn.library._handle)
    tmp.cleanup()
    print('seed blocks copies damp runtime',seed,m,d,damp,time.time()-start)
    np.set_printoptions(precision=3,suppress=True,linewidth=150)
    report(trial,*(np.concatenate(x) for x in zip(*data)))
if __name__=='__main__':run(*map(int,sys.argv[1:4]),float(sys.argv[4]))
