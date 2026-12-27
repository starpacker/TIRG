"""Scalar-only exact finite-degree quadrature for the frozen improved Hodge score trials.
No changes to the existing polynomial potentials or fitting."""
from passive_second_mehler import SecondLead,calc_b,roots_jacobi,M,N,K,i0,dot,features,apply
import numpy as np,json,time
from pathlib import Path
here=Path(__file__).resolve().parent
class Fast:
    def __init__(self,m=3.5,c=41.2):
        self.S=S=SecondLead(m,c);self.hnodes=[];self.enodes=[]
        for p in [3,5]:
            n=(p*int(K.max()/9)+2)//2;beta=p*m/9-1
            u,w=roots_jacobi(n,0,beta);u=(u+1)/2;w*=2**(-beta-1)/9
            for ui,wi in zip(u,w):
                e=ui**np.rint(K/9).astype(int);e2=e*e;Vu=e2/S.q
                alpha2=Vu.sum()/2;s2=-S.sums(Vu)
                a=S.alpha0 if p==3 else alpha2;sv=S.s0 if p==3 else s2
                const=(S.s0[i0]*alpha2+s2[i0]*S.alpha0)if p==3 else s2[i0]*alpha2
                c0=0.
                for i,(j,k,f)in enumerate(S.sk.terms):
                    q=np.flatnonzero(j==i0)
                    if len(q):c0+=e2[i]*f[q[0]]
                T=np.zeros(N)
                if p==5:
                    for k,(i,j,f)in enumerate(S.adjterms):T[k]=np.dot(e2[i],f)
                self.hnodes.append((p,e,wi,a,sv,const,c0,np.dot(e2,sv),T))
        for p in [2,4]:
            n=(p*int(K.max()/9)+2)//2;beta=p*m/9-1
            u,w=roots_jacobi(n,0,beta);u=(u+1)/2;w*=2**(-beta-1)/9
            for ui,wi in zip(u,w):
                e=ui**np.rint(K/9).astype(int);e2=e*e;Vu=e2/S.q
                cov2,beta2=S.cov(Vu)
                g0=S.const+S.cov0 if p==2 else -cov2
                b=S.beta0 if p==2 else -beta2
                c0=0.
                for i,(j,k,f)in enumerate(S.sk.terms):
                    at=np.flatnonzero(j==i0)
                    if len(at):c0+=e2[i]*f[at[0]]
                T=np.zeros(N)
                if p==4:
                    for k,(i,j,f)in enumerate(S.adjterms):T[k]=np.dot(e2[i],f*S.gc[k])
                self.enodes.append((p,e,wi,g0,b,c0,np.dot(e2,b),T))
        self.fit=np.array(json.loads((here/'passive_second_residual_fit.json').read_text())['rows'][0]['coeff'])
    def h1(self,X):
        S=self.S
        v=-S.s0[i0]*S.alpha0*X[:,i0].real
        for p,e,w,a,sv,const,c0,ss,T in self.hnodes:
            Y=X*e;F=M.field(Y);Y2=M.modes(F*F);C=a*Y if p==3 else a*Y-M.modes(F**3)/6
            A=S.sk.act(Y,C)-.5*sv*Y2;A[:,i0]+=const
            div=c0*C[:,i0].real-ss*Y[:,i0].real
            if p==5:div-=.5*dot(T*Y,Y2)
            v+=w*(-dot(S.q*Y,A)+div)
        return v
    def ell0(self,X):
        S=self.S;v=np.zeros(len(X))
        for p,e,w,g0,b,c0,ss,T in self.enodes:
            Y=X*e
            g=np.zeros_like(Y)if p==2 else S.DG(Y,Y)/2;g[:,i0]+=g0
            A=S.sk.act(Y,g)+b*Y
            div=c0*g[:,i0].real+ss
            if p==4:div+=2*dot(T*Y,Y)
            v+=w*(-dot(S.q*Y,A)+div)
        return v
    def eval(self,X):
        S=self.S;h0,_=S.h0(X);h1=self.h1(X);_,_,_,Bz,_=calc_b(X)
        ell=self.ell0(X);_,_,_,even=features(X);ell+=apply(even,self.fit)[0]
        return h0+h1+S.c*Bz,ell
if __name__=='__main__':
    from active_calibration import realnoise
    rng=np.random.default_rng(202612270650);t=time.time();F=Fast();S=F.S;X=realnoise(rng,16,N)/np.sqrt(S.q)
    a,b=F.eval(X);t1=time.time();h0,_=S.h0(X);h1,_=S.h1(X);_,_,_,Bz,_=calc_b(X)
    ell,_,_=S.eval(X,S.C(X));_,_,_,even=features(X);ell+=apply(even,F.fit)[0]
    er=[float(np.max(abs(a-(h0+h1+S.c*Bz)))),float(np.max(abs(b-ell)))]
    print("errors",er,flush=True);assert max(er)<1e-8
    r=dict(scope='scalar-only replay of frozen improved Hodge potentials, no new fit',seed=202612270650,n=len(X),max_abs=er,fast_seconds=t1-t,full_seconds=time.time()-t1)
    (here/'fast_hodge_score_values.json').write_text(json.dumps(r,indent=2)+'\n');print(r)
