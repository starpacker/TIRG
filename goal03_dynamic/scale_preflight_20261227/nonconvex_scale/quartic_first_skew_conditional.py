"""Shared exact-in-time Gaussian first skew conditional polynomial and Poisson operator
for all 427 actual quartic time-odd witnesses. Floating kernel arithmetic."""
from physical_quartic_batch_tangent import *
from fixed_witness_wick_resolvent import words,integ,raw_poly
from collections import defaultdict
from scipy.sparse import csr_matrix
from math import factorial
class SkewConditional:
    def __init__(self,Bs):
        self.Bs=Bs;self.keys=np.asarray(M.keys)
        U=[];P=[];t=time.time()
        for row,(W,T,R)in enumerate(zip(Bs.W,Bs.T,Bs.R)):
            ix=[M.idx[tuple(k)]for k in W];out=defaultdict(float)
            for ts,sgn in [(T,.5),(R,-.5)]:
                tt=.004*ts
                for i,ki in enumerate(ix):
                    if not tt[i]:continue
                    rem=[j for j in range(4)if j!=i]
                    for n in range(3):
                        for sel in combinations(rem,n):
                            oth=[j for j in rem if j not in sel];target=tuple(self.keys[ki]+sum((self.keys[ix[j]]for j in sel),np.zeros(3,int)))
                            ext=tuple(ix[j]for j in oth)
                            pref=sgn*factorial(2)/factorial(2-n)*np.prod([1/q[ix[j]]for j in sel])
                            paired=tuple((q[ix[j]],tt[j])for j in sel);unpaired=tuple((q[ix[j]],tt[j])for j in oth);cache={}
                            for wd,m in words(2-n,target):
                                full=wd+tuple(N-1-ix[j]for j in sel);a,b=full
                                Bi=(K[a]+K[b]-K[ki])/2;Ba=(K[ki]+K[b]-K[a])/2;Bb=(K[ki]+K[a]-K[b])/2
                                coef=Bi-(q[ki]*Bi+q[a]*Ba+q[b]*Bb)/(q[ki]+q[a]+q[b])
                                if not coef:continue
                                lam=sum(q[j]for j in wd)
                                if lam not in cache:cache[lam]=integ(q[ki],tt[i],paired,unpaired,lam)
                                out[tuple(sorted(wd+ext))]+=pref*m*coef*cache[lam]
            U.append(raw_poly(out));P.append(raw_poly({w:v/sum(q[k]for k in w)for w,v in out.items()if w}))
        ws=sorted(set(w for p in U+P for w in p),key=lambda x:(len(x),x));idx={w:i for i,w in enumerate(ws)}
        def mat(polys):
            I=[];J=[];V=[]
            for j,p in enumerate(polys):
                for w,c0 in p.items():I.append(idx[w]);J.append(j);V.append(c0)
            return csr_matrix((V,(I,J)),shape=(len(ws),len(polys)))
        self.U=mat(U);self.P=mat(P);self.ws=ws;self.group=[(k,np.array([w for w in ws if len(w)==k],int).reshape(-1,k))for k in [1,3,5]]
        print('polys built',len(ws),self.U.nnz,self.P.nnz,'elapsed',time.time()-t,flush=True)
        transforms=[(p,s)for p in permutations(range(3))for s in product([-1,1],repeat=3)]
        self.rot=np.array([[M.idx[tuple(k)]for k in self.keys[:,p]*s]for p,s in transforms])
    def eval(self,X,C,G,orient):
        # Evaluate same canonical polynomial on rotated field; directional drift follows identical permutation.
        i=self.rot[orient];Y=X[:,i];A=C[:,i];B=G[:,i]
        u=np.zeros((len(X),self.Bs.n));v=u.copy();w=u.copy();off=0
        for k,ix in self.group:
            n=len(ix)
            for start in range(0,n,512):
                z=ix[start:start+512];F=Y[:,z];f=np.prod(F,axis=-1);ga=np.zeros_like(f);gb=np.zeros_like(f)
                for j in range(k):
                    jj=[l for l in range(k)if l!=j];p=np.prod(F[:,:,jj],axis=-1)if jj else np.ones_like(f)
                    ga+=A[:,z[:,j]]*p;gb+=B[:,z[:,j]]*p
                sl=slice(off+start,off+start+len(z));u+=(f@self.U[sl]).real;v+=(ga@self.P[sl]).real;w+=(gb@self.P[sl]).real
            off+=n
        return u,v,w
class GaussianSkew:
    def __init__(self,h):
        self.C=Chain(h);self.Q=Fast(2.974,0.).S
    def a(self,X):
        F,KF=M.field(np.stack([X,K*X]));b=M.modes(F*KF)-.5*K*M.modes(F*F);_,grad=self.Q.h0(X)
        return b-grad
    def step(self,X,V,z):
        Y=self.C.a*X+self.C.sig*z
        U=self.C.a*V+self.C.beta*(self.a(X)+self.a(Y))
        return Y,U
