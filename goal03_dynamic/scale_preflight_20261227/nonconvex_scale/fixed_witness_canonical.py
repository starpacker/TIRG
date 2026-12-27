"""Prior six-term witness with canonical time origins, same stationary observable mean.
Estimator changes; old numerical sign estimate not transferable without new evaluation."""
from fixed_witness_duhamel import Duhamel,RefChain
from quartic_camera_stationarity_basis import canon
from physical_quartic_batch_tangent import Basis,M,N,K,realnoise
from fractions import Fraction
from itertools import combinations
from collections import defaultdict
import numpy as np,json,time
from pathlib import Path
here=Path(__file__).resolve().parent
class CanonicalDuhamel(Duhamel):
    def __init__(self,C):
        super().__init__(C);B=Basis();idx={tuple((tuple(k),i)for k,i in x):j for j,x in enumerate(B.orbits)};v=defaultdict(Fraction)
        for modes,pat,w in self.weights:
            k,s=canon([tuple(i)for i in modes],list(map(int,pat)))
            if s:v[idx[k]]+=2*Fraction(w)*s
        self.noise_terms=[];self.pats=[];self.terms=[];self.v=v;P=defaultdict(float);U=defaultdict(float)
        for j,a in v.items():
            ix=np.array([M.idx[tuple(k)]for k in B.W[j]],int);q=K[ix]+2.974
            pairs=[]
            for k,l in combinations(range(4),2):
                if ix[k]+ix[l]==N-1:
                    r=[z for z in range(4)if z not in [k,l]];pairs.append((k,l,*r))
            patterns=[]
            for t,w in [(B.T[j],float(a)/2),(B.R[j],-float(a)/2)]:
                fc=[np.exp(-q[k]*.004*abs(t[k]-t[l]))/q[k]for k,l,_,_ in pairs]
                const=sum(fc[i]*fc[l]for i,(a0,b0,c0,d0)in enumerate(pairs)for l,(a1,b1,c1,d1)in enumerate(pairs)if l>i and {a0,b0}=={c1,d1})
                patterns.append((np.array(t,int),w,fc,const))
                f=w*np.exp(-.004*np.dot(q,t));terms=[(tuple(sorted(ix)),1.)]
                terms.extend((tuple(sorted([ix[k],ix[l]])),-1/q[i])for i,j,k,l in pairs)
                terms.append(((),sum(1/(q[a0]*q[a1])for i,(a0,b0,c0,d0)in enumerate(pairs)for l,(a1,b1,c1,d1)in enumerate(pairs)if l>i and {a0,b0}=={c1,d1})))
                for word,z in terms:U[word]+=f*z;P[word]+=f*z/q.sum()
                for k in range(4):
                    if t[k]:self.pats.append((ix,.004*np.asarray(t),w,k))
            self.noise_terms.append((ix,pairs,patterns));self.terms.append(dict(ix=[ix],q=q,c4=sum(w*np.exp(-.004*np.dot(q,t))for t,w,fc,const in patterns)))
        self.u=dict(U);self.p=dict(P)
def run28():
    t=time.time();W=CanonicalDuhamel(RefChain(.001));rng=np.random.default_rng(202612270664);X=realnoise(rng,8,N)/np.sqrt(K+2.974);err=W.check(X,rng);B=Basis();U=[];dt=.004
    for j,w in W.v.items():
        ix=np.array([M.idx[tuple(k)]for k in B.W[j]]);q=K[ix]+2.974
        # stationary OU conditional initial Wick monomial evaluated independently.
        a=W.initial_wick(X,ix);pp=[(i,j)for i,j in combinations(range(4),2)if ix[i]+ix[j]==N-1]
        a+=sum(1/(q[i]*q[k])for (i,j),(k,l) in combinations(pp,2)if not {i,j}&{k,l});kap=(np.exp(-dt*np.dot(q,B.T[j]))-np.exp(-dt*np.dot(q,B.R[j])))/2
        U.append(float(w)*kap*a.real)
    u=W.polygrad(X,'u')[0];ex=np.sum(U,axis=0);e=float(np.max(abs(ex-u)))
    out=dict(scope='canonical stationary witness equivalence, independent OU conditional check; old shifted estimator not reused',weights={str(k):str(v)for k,v in W.v.items()},conditional_check=e,original_dual_check=list(err),elapsed=time.time()-t)
    (here/'fixed_witness_canonical.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run28()
