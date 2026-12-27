"""First Duhamel correction of the *observed* frozen Wick camera conditional under physical passive drift.
Gaussian contractions, time quadrature diagnostic. No physical continuum claim."""
from fixed_witness_dual_pilot import *
from numpy.polynomial.legendre import leggauss
from itertools import combinations
class Duhamel(Dual):
    def __init__(self,C):
        super().__init__(C);self.Q=K+mref;self.keys=np.asarray(M.keys)
        self.pats=[]
        for ix,pairs,patterns in self.noise_terms:
            for t,w,_,_ in patterns:
                for i in range(4):
                    if t[i]==0:continue
                    self.pats.append((ix,np.asarray(t)*.004,w,i))
        # Need untruncated square coefficient at sums of visible camera modes, direct sparse convolution.
        self.square_pairs={}
        ids=set(tuple(self.keys[j]+self.keys[k])for ix,_,_,i in self.pats for j in ix for k in ix)
        for mode in ids:
            v=[]
            for i,k in enumerate(self.keys):
                j=M.idx.get(tuple(np.array(mode)-k),None)
                if j is not None:v.append((i,j))
            self.square_pairs[mode]=np.array(v,dtype=int).reshape((-1,2))
    def sq(self,Y,mode):
        a=self.square_pairs[tuple(mode)]
        return np.sum(Y[:,a[:,0]]*Y[:,a[:,1]],axis=1)
    def initial_wick(self,X,indices):
        if len(indices)==0:return np.ones(len(X),complex)
        v=[X[:,j]for j in indices];r=np.prod(v,axis=0)
        for i,j in combinations(range(len(indices)),2):
            if indices[i]+indices[j]==N-1:
                rest=[v[k]for k in range(len(v))if k not in (i,j)]
                r-=np.prod(rest,axis=0)/self.Q[indices[i]] if rest else 1/self.Q[indices[i]]
        return r
    def u1(self,X,nq=6,r=0.):
        # r=OU prehistory parameter so this equals P^gamma_r u1. Physical perturbation acts only during movie.
        nodes,weights=leggauss(nq);out=np.zeros(len(X));q=self.Q;cache={}
        for lo,hi in zip(np.arange(4)*.004,np.arange(1,5)*.004):
            these=[p for p in self.pats if p[1][p[3]]>=hi-1e-14]
            for nd,wt in zip(nodes,weights):
                s=(lo+hi)/2+(hi-lo)*nd/2;Y=X*np.exp(-q*(r+s));v2=-np.expm1(-2*q*(r+s))/q;alpha=mref-1-v2.sum()/2
                gen=alpha*Y-M.modes(M.field(Y)**3)/6;out0=np.zeros(len(X))
                SQ={key:self.sq(Y,key)for key in self.square_pairs}
                for ix,t,w,i in these:
                    ki=ix[i];remaining=[j for j in range(4)if j!=i]
                    coeff=w*np.exp(-q[ki]*(t[i]-s));res=np.zeros(len(X),complex)
                    for k in range(4):
                        for sel in combinations(remaining,k):
                            rem=[j for j in remaining if j not in sel]
                            if k==0:der=gen[:,ki]
                            elif k==1:
                                j=ix[sel[0]];der=alpha*(j+ki==N-1)-.5*SQ[tuple(self.keys[ki]+self.keys[j])]
                            elif k==2:
                                mode=tuple(self.keys[ki]+sum((self.keys[ix[j]]for j in sel),np.zeros(3,int)));m=M.idx.get(mode,None)
                                der=-Y[:,m]if m is not None else 0.
                            else:
                                mode=self.keys[ki]+sum((self.keys[ix[j]]for j in sel),np.zeros(3,int));der=-float(np.all(mode==0))
                            cross=1.
                            for j in sel:
                                lam=q[ix[j]];cross*=(np.exp(-lam*abs(s-t[j]))-np.exp(-lam*(s+t[j]+2*r)))/lam
                            key=tuple(ix[j]for j in rem)
                            if key not in cache:cache[key]=self.initial_wick(X,key)
                            remmean=cache[key]*np.exp(-sum(q[ix[j]]*(t[j]+r)for j in rem))
                            res+=der*cross*remmean
                    out0+=coeff*res.real
                out+=wt*(hi-lo)/2*out0
        return out
def run(seed=202612270627):
    rng=np.random.default_rng(seed);X,p=sample(rng,64);C=RefChain(.001);W=Duhamel(C);t=time.time()
    v6=W.u1(X,nq=6);v12=W.u1(X,nq=12);v24=W.u1(X[:8],nq=24)
    u0,g=W.polygrad(X,'u');pv,pg=W.polygrad(X)
    Cvec=(mref-1)*X-M.modes(M.field(X)**3)/6;static=dot(Cvec,pg)
    # physical initial states, no true conditional computed yet.
    out=dict(scope='original observed Wick witness first exact Duhamel derivative formula; floating time quadrature, empirical passive Gibbs field norms only',seed=seed,n=len(X),proposals=p,u0_RMS=float(np.mean(u0*u0)**.5),first_Duhamel_RMS=float(np.mean(v12*v12)**.5),first_residual_trial_RMS=float(np.mean((v12+static)**2)**.5),C_grad_RMS=float(np.mean(static*static)**.5),six_twelve_max=float(np.max(abs(v6-v12))),twelve_twentyfour_max=float(np.max(abs(v12[:8]-v24))),elapsed=time.time()-t)
    (here/'fixed_witness_duhamel.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run()
