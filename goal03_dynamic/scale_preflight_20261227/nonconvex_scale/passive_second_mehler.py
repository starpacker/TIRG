"""Exact ABC first Hodge correction for centered second leading vector −F0 grad(h0+cB00).
Matrix-free finite-degree Mehler formula, floating actual passive Gibbs diagnostics."""
from passive_second_hodge_trial import *
class SecondLead(Potential):
    def __init__(self,m=3.5,c=41.2):
        super().__init__(m);self.c=c;self.gc=[];self.fc=[]
        for i,(j,k,f)in enumerate(self.sk.terms):
            Bi=(K[j]+K[k]-K[i])/2;Bj=(K[i]+K[k]-K[j])/2;Bk=(K[i]+K[j]-K[k])/2
            p=(self.q[i]*Bi+self.q[j]*Bj+self.q[k]*Bk)/(self.q[i]+self.q[j]+self.q[k])
            self.gc.append(p-c/2)
        self.const=-self.sk.div[i0].real-c
        self.cov0,self.beta0=self.cov(self.V0)
    def DG(self,Y,w):
        out=np.zeros_like(Y)
        for i,(j,k,f)in enumerate(self.sk.terms):out[:,N-1-i]=2*np.sum(self.gc[i]*Y[:,k]*w[:,j],axis=-1)
        return out
    def G0(self,Y):
        g=self.DG(Y,Y)/2;g[:,i0]+=self.const;return g
    def cov(self,V):
        alpha=np.dot(self.gc[i0],V[self.sk.terms[i0][0]])
        beta=np.zeros(N)
        for i,(j,k,f)in enumerate(self.sk.terms):beta[N-1-i]=2*np.dot(f*self.gc[i],V[k])
        return alpha,beta
    def makecomp(self,X,u,p):
        e=u**np.rint(K/9).astype(int);Y=X*e;Vu=e*e/self.q
        cov2,beta2=self.cov(Vu)
        if p==2:
            g=np.zeros_like(Y);g[:,i0]=self.const+self.cov0;beta=self.beta0
        else:
            g=self.DG(Y,Y)/2;g[:,i0]-=cov2;beta=-beta2
        A=self.sk.act(Y,g)+beta*Y
        return e,Y,g,beta,A
    def DA(self,Y,g,beta,w,p):
        f=-self.sk.act(Y,w)
        d=self.sk.act(w,g)+beta*w;a=self.factadj(g,w)+beta*w
        if p==4:
            d+=self.sk.act(Y,self.DG(Y,w));a+=self.DG(Y,f)
        return d,a
    def eval(self,X,v,extra=0):
        # W has p2/p4 integrands for gradient and antisymmetric derivative.
        out=np.zeros_like(X);h=np.zeros(len(X));dh=np.zeros_like(X)
        for p in [2,4]:
            n=(p*int(K.max()/9)+2)//2+extra;beta=p*self.m/9-1
            nodes,ww=roots_jacobi(n,0,beta);weights=ww*2**(-beta-1)/9
            for u,wgt in zip((nodes+1)/2,weights):
                e,Y,g,beta,A=self.makecomp(X,u,p);e2=e*e;QY=self.q*Y
                d,a=self.DA(Y,g,beta,e*v,p);out+=wgt*e*(d-a)
                _,aQ=self.DA(Y,g,beta,QY,p)
                c0=0.
                for i,(j,k,f)in enumerate(self.sk.terms):
                    at=np.flatnonzero(j==i0)
                    if len(at):c0+=e2[i]*f[at[0]]
                div=c0*g[:,i0].real+np.dot(e2,beta);G=np.zeros_like(X)
                if p==4:
                    # T_k=sum_i,j e_i² f_ij g_ijk. For fixed k, g triad same regardless output.
                    T=np.zeros(N)
                    for k,(i,j,f)in enumerate(self.adjterms):T[k]=np.dot(e2[i],f*self.gc[k])
                    div+=2*dot(T*Y,Y)
                    er=np.zeros_like(Y);er[:,i0]=1
                    G+=c0*self.DG(Y,er)+4*T*Y
                h+=wgt*(-dot(QY,A)+div)
                dh+=wgt*e*(-self.q*A-aQ+G)
        return h,dh,out
def run(seed=202612270623,n=192):
    rng=np.random.default_rng(seed);X,pr=sample(rng,n);S=SecondLead();t=time.time()
    # First exact Hodge data and true passive current trial.
    b,B,DB,Bz,F=calc_b(X);h0,dh0=S.h0(X);h1,dh1=S.h1(X)
    hc=h0+h1+c*Bz;gc=dh0+dh1+c*DB;a=b-dh0-dh1;R1=-F1v(S,X,S.C(X))
    Rell=-(S.sk.act(X,gc)+F1v(S,X,gc))+hc[:,None]*R1
    G0=S.G0(X);lead=-S.sk.act(X,G0);assert np.max(abs(G0-(dh0+c*DB)))<1e-10
    ell,grad,F2C=S.eval(X,S.C(X));res=Rell-lead-F2C
    # independent finite directional derivative of ell, and extra nodes agreement
    e=realnoise(rng,4,N);eps=1e-5;xx=X[:4]
    ep,_,_=S.eval(xx+eps*e,S.C(xx+eps*e));em,_,_=S.eval(xx-eps*e,S.C(xx-eps*e))
    fd=np.max(abs((ep-em)/(2*eps)-dot(grad[:4],e)));assert fd<1e-5
    e2,g2,f2=S.eval(xx,S.C(xx),extra=3);err=max(np.max(abs(g2-grad[:4])),np.max(abs(f2-F2C[:4])));assert err<1e-9
    out=dict(scope='actual physical passive Gibbs second leading-vector correction, polynomial exact quadrature formulas, floating empirical residuals; no camera KL',seed=seed,n=n,proposals=pr,Rell=stats(np.linalg.norm(Rell,axis=1)),lead=stats(np.linalg.norm(lead,axis=1)),omitted=stats(np.linalg.norm(Rell-lead,axis=1)),corrected_residual=stats(np.linalg.norm(res,axis=1)),F2C=stats(np.linalg.norm(F2C,axis=1)),ell=stats(ell),grad_ell=stats(np.linalg.norm(grad,axis=1)),FD_gradient=float(fd),extra_nodes=float(err),elapsed=time.time()-t)
    (here/'passive_second_mehler.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run()
