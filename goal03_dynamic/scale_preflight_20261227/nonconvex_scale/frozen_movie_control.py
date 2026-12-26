"""Exact whole-window OU control for already-frozen nonadditive A polynomial.
Raw time-odd quartic mean equals old Wick witness mean by stationary inversion
and shift nulls. Original-camera second moment kept separately, no orbit variance."""
from trapezoid_kernel import *
from itertools import combinations,permutations,product
from fractions import Fraction
class FrozenMovie:
    def __init__(self,C,frame=.004):
        self.C=C;self.frame=frame;self.T=4*frame
        data=json.loads((here.parent/'audit_sparse_witness.json').read_text())['allrows_6']
        self.terms=[];self.reference_fraction=data['reference_fraction_lower'];self.weights=data['weights']
        for modes,pat,w in data['weights']:
            W=np.array(modes,int);pat=np.array(pat,int);weight=float(Fraction(w));orig=[C.model.idx[tuple(k)]for k in W]
            orb=[[C.model.idx[tuple(k)]for k in W[:,p]*np.array(s)]for p in permutations(range(3))for s in product([-1,1],repeat=3)]
            ix=np.array([orig,*orb]);q=C.q[orig];pairs=[]
            for i,j in combinations(range(4),2):
                if np.array_equal(W[i],-W[j]):pairs.append((i,j,*[k for k in range(4)if k not in (i,j)]))
            pairings=[(i,j,k,l)for i,j,k,l in pairs if i==0 and np.array_equal(W[k],-W[l])]
            # original frozen Wick covariance: original rates/mass and detector noise, fixed frame .004
            oldq=C.model.K[orig]+2.974;noise={9:.0007476619160650642,18:.00043839161449976796,45:.0002236587457687685}
            # all forward shifts and reversed patterns, exact frozen weights
            coeff4=0.;coeff2=np.zeros(len(pairs));patterns=[]
            N=5-int(max(pat))
            for shift in range(N):
                for t,sign in [(pat+shift,1),(4-pat-shift,-1)]:
                    wgt=weight*sign/N;d=t*frame;factors=np.exp(-q*d)
                    coeff4+=wgt*np.prod(factors)
                    for u,(i,j,k,l) in enumerate(pairs):
                        cov=np.exp(-q[i]*abs(d[i]-d[j]))/q[i]
                        coeff2[u]+=wgt*cov*factors[k]*factors[l]
                    # old observed Wick coefficients, not refitted
                    oc=[np.exp(-oldq[i]*.004*abs(t[i]-t[j]))/oldq[i]+(noise[int(C.model.K[orig[i]])]if t[i]==t[j]else 0.)for i,j,k,l in pairs]
                    const=sum(oc[u]*oc[next(v for v,pair in enumerate(pairs)if set(pair[:2])=={k,l})]for u,(i,j,k,l) in enumerate(pairs)if i==0 and np.array_equal(W[k],-W[l]))
                    patterns.append((t,wgt,oc,const))
            den4=-np.expm1(-self.T*q.sum());den2=np.array([-np.expm1(-self.T*(q[k]+q[l]))for i,j,k,l in pairs])
            self.terms.append(dict(ix=ix,q=q,pairs=pairs,pairings=pairings,patterns=patterns,p4=coeff4/den4,p2=coeff2/den2,c4=coeff4,c2=coeff2))
    def poly(self,A,observed=False):
        # A shape (5,n,N); all orientations only for mean; observed fixed only
        total=np.zeros((A.shape[1],1 if observed else 49))
        for d in self.terms:
            ix=d['ix'][:1]if observed else d['ix']
            for t,wgt,oc,const in d['patterns']:
                vals=[A[t[i]][:,ix[:,i]]for i in range(4)]
                v=np.prod(vals,axis=0)
                if observed:
                    for (i,j,k,l),cov in zip(d['pairs'],oc):v-=cov*vals[k]*vals[l]
                    v+=const
                total+=wgt*v.real
        return total
    def psi(self,X,conditional=False):
        out=np.zeros((len(X),49))
        for d in self.terms:
            q=d['q'];v=[X[:,d['ix'][:,i]]for i in range(4)]
            h4=np.prod(v,axis=0)
            for i,j,k,l in d['pairs']:h4-=v[k]*v[l]/q[i]
            h4+=sum(1/(q[i]*q[k])for i,j,k,l in d['pairings'])
            coeff4=d['c4']if conditional else d['p4'];coeff2=d['c2']if conditional else d['p2']
            out+=coeff4*h4.real
            for (i,j,k,l),coef in zip(d['pairs'],coeff2):
                out+=coef*(v[k]*v[l]-(1/q[k] if d['ix'][0,l]==self.C.N-1-d['ix'][0,k]else 0.)).real
        return out
    def control(self,Y,U):
        raw=self.poly(Y);adj=raw-self.poly(U)+self.psi(Y[-1])-self.psi(U[-1])
        return np.column_stack([raw[:,0],raw[:,1:].mean(1),adj[:,0],adj[:,1:].mean(1)])
    def observe(self,Y,eps):
        # properly conjugate noise by real Fourier construction; selected camera modes only
        z=Y.copy()
        for key,sigma in [((1,0,0),.0007476619160650642),((1,1,0),.00043839161449976796),((1,2,0),.0002236587457687685)]:
            i=self.C.model.idx[key];j=self.C.N-1-i
            z[...,i]+=np.sqrt(sigma)*eps[...,i];z[...,j]+=np.sqrt(sigma)*eps[...,j]
        return self.poly(z,True)[:,0]**2
    def direct_conditional(self,X):
        out=np.zeros((len(X),49))
        for d in self.terms:
            q=d['q'];v=[X[:,d['ix'][:,i]]for i in range(4)]
            for t,wgt,oc,const in d['patterns']:
                dt=t*self.frame;m=np.exp(-q*dt);mu=[m[i]*v[i]for i in range(4)]
                raw=np.prod(mu,axis=0)
                def cov(i,j):return (np.exp(-q[i]*abs(dt[i]-dt[j]))-np.exp(-q[i]*(dt[i]+dt[j])))/q[i]
                for i,j,k,l in d['pairs']:raw+=cov(i,j)*mu[k]*mu[l]
                for i,j,k,l in d['pairings']:raw+=cov(i,j)*cov(k,l)
                out+=wgt*raw.real
        return out
if __name__=='__main__':
 C=TrapChain(h=.004);W=FrozenMovie(C);rng=np.random.default_rng(202612270591);X=C.initial(rng,12)
 a=W.direct_conditional(X);b=W.psi(X,conditional=True);print('independent conditional expansion max difference',np.max(abs(a-b)), 'max q',np.max(abs(a)))
 assert np.max(abs(a-b))<1e-13
 # test exact time reversal and zero residual if actual=reference
 Z=np.stack([C.initial(rng,12)for _ in range(5)])
 assert np.max(abs(W.poly(Z)+W.poly(Z[::-1])))<1e-13
 assert np.max(abs(W.control(Z,Z)[:,2:]))<1e-13
 out=dict(seed=202612270591,conditional_residual_max=float(np.max(abs(a-b))),max_conditional=float(np.max(abs(a))),reverse_odd_max=float(np.max(abs(W.poly(Z)+W.poly(Z[::-1])))),frozen_weights=W.weights,reference_fraction=W.reference_fraction)
 (here/'frozen_movie_control_audit.json').write_text(json.dumps(out,indent=2)+'\n')
