"""Use the full cubic launch correction before applying Gaussian integration by parts."""
from commute import *
from functools import lru_cache

class Trial:
    def __init__(self,t=56):
        q=force.K+2.67010586735269
        a=np.sqrt(1-2*h*q)
        i,j,p,k,r=force.tables[1].T
        ok=(k>=0)&(r!=0)
        i,j,k,r=[x[ok] for x in (i,j,k,r)]
        ar=a[i]*a[j]*a[k]
        C=.01*h*q[k]*(1+(i!=j).astype(int))*r*a[i]*a[j]/(1-ar)
        C*=1-(1-.94*(1-ar))**t
        alpha=np.sum(.02*force.K/q)*h*q[61]/(1-a[61])*(1-(1-.94*(1-a[61]))**t)
        self.d=alpha-((k==61)/q[i])@C
        self.C=C
        self.i,self.j,self.k=i,j,122-k
        M=np.zeros((123,123))
        triples=np.column_stack([i,j,122-k])
        for l in range(3):
            np.add.at(M,(122-triples[:,l],triples[:,(l+1)%3]),C)
        self.M=M[vis]
        u,v,w=np.unique(np.sort(triples,axis=1),axis=0,return_inverse=True,return_counts=True)
        x,y,z=u.T
        self.var=alpha**2/q[61]+((1+(x==y).astype(int)+(y==z).astype(int))*np.bincount(v,weights=C)**2/(q[x]*q[y]*q[z])).sum()
    def score(self,x):
        return self.d*x[:,61].real+((x[:,self.i]*x[:,self.j]*x[:,self.k]).real@self.C)
    def grad(self,x):
        res=np.zeros_like(x)
        z=np.einsum('bk,bik,ik->bi',x,x[:,other],self.M)
        res[:,vis]=z
        res[:,122-vis]=z.conj()
        return res
    def __call__(self,x,y,m,P,Y,g0,J,g,r,wt,re,ro,ratio,fx,le,lo):
        u,v=self.score(x),self.score(y)
        e=1+.5*(u**2-self.var)
        d=1+.5*(v**2-self.var)
        f=fx[:,ix]
        t=self.grad(y)[:,ix]
        s=lambda z:z[:,None,None]
        M=m[:,ix]
        def term(q,z):
            return s(wt)*(s(q)*(poly(M)-lam[:11]*P)+h*diff(M,Y,z+s(q)*J[:,ix]))
        # Change in H(eta)-eta D from H(1)-D
        E=re*(d-1)+ro*v
        O=ro*(d-1)+re*v
        F=le*(e-1)+lo*u
        G=lo*(e-1)+le*u
        A=s(O)*g[:,ix]+s(E)*r[:,ix]-s(G)*f+2*s(re*v+ro)*t
        B=s(E)*g[:,ix]+s(O)*r[:,ix]-s(F)*f+2*s(ro*v+re)*t
        return term(E-F,A),term(O-G,B)
def estimator(P,Y,Z):
    ev,od=np.moveaxis(rows(P,Y[:,:5],Z[:,:5]),1,0)
    W=(Y[:,5][:,:,T]*Z[:,1][:,:,S]+Y[:,6][:,:,T]*Z[:,2][:,:,S])*P[:,:,M]
    Q=W.real.mean(1)
    return np.stack([ev,(Q-Q[:,ends])[:,keep]],axis=1)
def calc(seed=181246,m=4096,t=56):
    trial=Trial(t)
    print('OU density variance',trial.var)
    rng=np.random.default_rng(seed)
    tmp,op=force.prepare()
    out=[]
    for _ in range(m//64):
        x=aux(rng,64)/np.sqrt(q)
        def block():
            z=np.sqrt(2*h)*aux(rng,64)
            w,P,u=one(x,(1-h*q)*x+z,op,trial)
            _,_,v=one(x,(1-h*q)*x-z,op,trial)
            return w,P,(u+v)/2
        w,P,Y=block()
        _,_,Z=block()
        A=.5*(estimator(P,Y,Z)+estimator(P,Z,Y))
        out.append(np.column_stack([w,A.reshape(len(x),-1)]))
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(op.library._handle)
    tmp.cleanup()
    return np.vstack(out)
def summary(raw):
    w=raw[:,0]/raw[:,0].sum()
    y=raw[:,1:].reshape(-1,2,15)
    A=list(opt())
    B=list_filters()@coefficients().sum((1,2))[:,keep]
    for u in [*A,*B]:
        p=y@u
        m=w@p
        z=p.sum(1)
        print('mean raw, correction, combined, se',*m,z@w,np.sqrt((w**2)@(z-z@w)**2))
if __name__=='__main__':
    pth=Path(__file__).with_name('trial.npz')
    if not pth.exists():np.savez(pth,z=calc())
    summary(np.load(pth)['z'])
