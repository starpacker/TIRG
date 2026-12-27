"""Explicit scalar Gaussian Hodge potential and gradient, first correction.
Exact finite-degree Jacobi integration formula; floating diagnostic."""
from passive_mehler_jacobi import *
class Potential(Jacobi):
    def h0(self,X):
        b,_,_,_,_=calc_b(X) # actual per-unit active drift
        dh=b-(self.sk.act(X,-self.q*X)+self.sk.div)
        l=-self.sk.div[i0].real
        return (dot(dh,X)+2*l*X[:,i0].real)/3,dh
    def component(self,X,u,p):
        e=u**np.rint(K/9).astype(int);Y=X*e;QY=self.q*Y;F=M.field(Y);e2=e*e
        # A=E[F0(Y_t) C(Y_t)] coefficient p-1 in exp(-m*t)
        Vu=e2/self.q;alpha2=Vu.sum()/2;s2=-self.sums(Vu)
        alpha=self.alpha0 if p==3 else alpha2;s=self.s0 if p==3 else s2
        const=(self.s0[i0]*alpha2+s2[i0]*self.alpha0) if p==3 else s2[i0]*alpha2
        C=alpha*Y if p==3 else alpha*Y-M.modes(F**3)/6
        A=self.sk.act(Y,C)-.5*s*M.modes(F*F);A[:,i0]+=const
        # Jacobian adjoint of nonconstant coefficient.
        Fw=-self.sk.act(Y,QY);DCFw=alpha*Fw if p==3 else alpha*Fw-.5*M.modes(F*F*M.field(Fw))
        Da=self.factadj(C,QY)+DCFw-M.modes(F*M.field(s*QY))
        # div weighted by e2. F derivative part: i+j+k=0, j=0.
        c0=0.
        for i,(j,k,f) in enumerate(self.sk.terms):
            q=np.flatnonzero(j==i0)
            if len(q):c0+=e2[i]*f[q[0]]
        ssum=np.dot(e2,s);div=c0*C[:,i0].real-ssum*Y[:,i0].real
        G=np.zeros_like(X);G[:,i0]=c0*alpha-ssum
        if p==5:
            T=np.zeros(N)
            for k,(i,j,f) in enumerate(self.adjterms):T[k]=np.dot(e2[i],f)
            Y2=M.modes(F*F);div-=.5*dot(T*Y,Y2)
            G-=c0*.5*Y2+.5*T*Y2+M.modes(F*M.field(T*Y))
        val=-dot(QY,A)+div;grad=e*(-self.q*A-Da+G)
        return val,grad
    def h1(self,X,extra=0):
        # p=1 term only uniform; integral exactly 1/m.
        const=-self.s0[i0]*self.alpha0
        val=const*X[:,i0].real;grad=np.zeros_like(X);grad[:,i0]=const
        for p in [3,5]:
            n=(p*int(K.max()/9)+2)//2+extra;beta=p*self.m/9-1
            nodes,weights=roots_jacobi(n,0,beta);u=(nodes+1)/2;w=weights*2**(-beta-1)/9
            for x,wi in zip(u,w):
                a,g=self.component(X,x,p);val+=wi*a;grad+=wi*g
        return val,grad
def calc_b(X):
    F,KF=M.field(np.stack([X,K*X]));b=M.modes(F*KF)-.5*K*M.modes(F*F)
    B=-(1+K)*X-M.modes(F**3)/6
    DB=-.5*M.modes(F*F);DB[:,i0]-=1
    return b,B,DB,B[:,i0].real,F
def run(seed=202612270619,n=192):
    rng=np.random.default_rng(seed);X,p=sample(rng,n);Q=Potential(3.5);t=time.time()
    h0,dh0=Q.h0(X);h1,dh1=Q.h1(X);b,B,DB,Bz,F=calc_b(X);H=h0+h1;G=dh0+dh1
    e=realnoise(rng,4,N);eps=1e-5;a,g=Q.h1(X[:4]+eps*e);c,d=Q.h1(X[:4]-eps*e)
    err=float(np.max(abs((a-c)/(2*eps)-dot(dh1[:4],e))))
    # Independently verify scalar potential formula vs divergence of W_t using complete orthonorm basis, one point t=.016
    xx=X[:1];tt=.016;q=Q.q;et=np.exp(-q*tt);Y=xx*et
    directions=[]
    for i in range(i0):
        v=np.zeros(N,complex);v[i]=v[N-1-i]=1/np.sqrt(2);directions.append(v)
        v=np.zeros(N,complex);v[i]=1j/np.sqrt(2);v[N-1-i]=-1j/np.sqrt(2);directions.append(v)
    v=np.zeros(N,complex);v[i0]=1;directions.append(v);dirs=np.array(directions)
    W=-et*Q.A(xx,tt);df=-(Q.A(xx+eps*dirs,tt)-Q.A(xx-eps*dirs,tt))*et/(2*eps)
    div=dot(df,dirs).sum();exact=dot(q*xx,W)[0]-div
    u=np.exp(-9*tt);z=np.exp(-Q.m*tt);p1=-Q.m*Q.s0[i0]*Q.alpha0*xx[:,i0].real
    a3,g3=Q.component(xx,u,3);a5,g5=Q.component(xx,u,5)
    err2=abs(exact-(z*p1+z**3*a3+z**5*a5)[0])
    # centered weak gauge only; no source/mass change
    cv=41.2;hc=H+cv*Bz;gc=G+cv*DB
    out=dict(scope='actual original passive R3 Gibbs fields, exact polynomial potential formula in floating arithmetic, no camera KL',seed=seed,n=n,proposals=p,mass=Q.m,h0=stats(h0),h1=stats(h1),H=stats(H),grad_H=stats(np.linalg.norm(G,axis=1)),centered_H=stats(hc),centered_gradient=stats(np.linalg.norm(gc,axis=1)),scalar_gradient_FD_abs=err,trace_replay_abs=float(err2),elapsed=time.time()-t)
    assert err<1e-6 and err2<1e-6
    (here/'passive_mehler_potential.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':run()
