"""Auxiliary exact-in-law MH of passive implicit trapezoid transition.
External H appears ONLY in reversible reference, not actual physical active models.
Floating root is tightly solved; empirical variance pilot, not exact arithmetic certificate."""
from strang_passive_kernel import *
from scipy.fft import fftn
class PassiveTrapReference(SplitChain):
    def __init__(self,R,r,h,H,ref_m=1.5):
        super().__init__(R,r,h);self.H=H;self.ref_m=ref_m;self.ref_b=H/ref_m
        self.beta/=2;self.A=1/self.beta-self.q;self.alpha=self.A.min()-self.L;assert self.alpha>0
        self.cap=1.5*max(0,ref_m-r)**2/self.model.u
        dif=(self.model.keys[:,None,:]-self.model.keys[None,:,:])%self.model.P;self.coord=tuple(dif[:,:,i]for i in range(3))
        self.outer=np.sqrt(self.beta[:,None]*self.beta[None,:]);self.diag=1-self.beta*(self.model.m[0]-r)
        self.accepted=0;self.proposed=0;self.rejection_proposals=0
    def D(self,X):
        v=super().D(X);v[:,self.model.i0]+=self.H;return v
    def mean(self,X):return self.a*X+self.beta*self.D(X)
    def sample(self,rng,n):
        got=[];N=self.N;K=self.model.K;u=self.model.u
        while sum(len(g)for g in got)<n:
            X=realnoise(rng,512,N)/np.sqrt(K+self.ref_m);X[:,self.model.i0]+=self.ref_b
            F=self.model.field(X);logw=(self.ref_m-self.r)*np.sum(abs(X)**2,axis=1)/2-u*np.mean(F**4,axis=(-3,-2,-1))/24
            assert np.max(logw)<=self.cap+1e-10
            ok=np.log(rng.random(len(X)))<logw-self.cap
            got.append(X[ok]);self.rejection_proposals+=len(X)
        return np.concatenate(got)[:n]
    def props(self,X):
        F=self.model.field(X);p=.5*np.sum((self.model.K+self.r)*abs(X)**2,axis=1)+self.model.u*np.mean(F**4,axis=(-3,-2,-1))/24-self.H*X[:,self.model.i0].real
        G=fftn(F*F,axes=(-3,-2,-1))/self.model.P**3;M=(self.model.u/2)*self.outer[None]*G[:,self.coord[0],self.coord[1],self.coord[2]]
        M[:,np.arange(self.N),np.arange(self.N)]+=self.diag
        assert np.max(abs(M-M.conj().transpose(0,2,1)))<1e-10
        L=np.linalg.cholesky(M);logdet=2*np.log(np.diagonal(L,axis1=1,axis2=2).real).sum(1)
        D=(self.model.m[0]-self.r)*X-self.model.u*self.model.modes(F**3)/6;D[:,self.model.i0]+=self.H
        return p,logdet,D
    def step(self,X,z,rng,cache):
        p,j,D=cache;U=self.a*X+self.c*z
        Y=self.solve(U+self.beta*D,tol=1e-12);p1,j1,D1=self.props(Y)
        fX=X-self.beta*D;fY=Y-self.beta*D1;mY=self.a*Y+self.beta*D1;mX=self.a*X+self.beta*D
        reverse=(fX-mY)/self.c;forward=(fY-mX)/self.c
        lr=p-p1+j-j1+.5*np.sum(abs(forward)**2-abs(reverse)**2,axis=1)
        alpha=np.exp(np.minimum(0,lr));ok=rng.random(len(X))<alpha;self.accepted+=int(ok.sum());self.proposed+=len(X)
        nextX=np.where(ok[:,None],Y,X);nextcache=(np.where(ok,p1,p),np.where(ok,j1,j),np.where(ok[:,None],D1,D))
        return nextX,nextcache,Y,U,alpha
if __name__=='__main__':
    R=PassiveTrapReference(3,1,.004,2.1,1.5);rng=np.random.default_rng(202612270602);start=time.time();X=R.sample(rng,12);print('sample',R.rejection_proposals,time.time()-start,flush=True);cache=R.props(X);ps=[]
    for j in range(120):
        X,cache,Y,U,alpha=R.step(X,realnoise(rng,len(X),R.N),rng,cache);ps.extend(alpha.tolist())
    out=dict(scope='passive reversible reference MH acceptance numerical pilot; source only reference',seed=202612270602,acceptance=R.accepted/R.proposed,mean_probability=np.mean(ps),root_residual=R.maxres,proposal_count=R.rejection_proposals,elapsed=time.time()-start)
    (here/'reversible_trapezoid_reference.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
