"""Frozen exact observed Wick witness, OU continuous resolvent and true-passive correction pilot.
Conditional detector analytically averaged. Paired step is diagnostic, not physical moment certificate."""
from centered_weak_movie_pilot import *
from collections import defaultdict
mref=2.974
class RefChain(StrangChain):
    def __init__(self,h):
        super().__init__(3,1.,h);self.model.m[0]=mref;self.q=K+mref;self.a=np.exp(-self.q*h);self.beta=-np.expm1(-self.q*h)/self.q/2;self.c=np.sqrt(-np.expm1(-2*self.q*h)/self.q);self.A=1/self.beta-self.q;self.alpha=self.A.min()-self.L
class Dual(FrozenMovie):
    def __init__(self,C):
        super().__init__(C,.004);p=defaultdict(float);u=defaultdict(float);self.noise_terms=[]
        for d in self.terms:
            ix=d['ix'][0];q=d['q'];c4=d['c4'];terms=[(tuple(ix),1.)]
            for i,j,k,l in d['pairs']:terms.append(((ix[k],ix[l]),-1/q[i]))
            terms.append(((),sum(1/(q[i]*q[k])for i,j,k,l in d['pairings'])))
            for word,w in terms:
                key=tuple(sorted(word));u[key]+=c4*w;p[key]+=c4*w/q.sum()
            # observer exact conditional expectation over all detector noise: remove same-time noise from its frozen Wick covariances.
            patterns=[]
            for t,wgt,oc,const in d['patterns']:
                fc=[np.exp(-q[i]*.004*abs(t[i]-t[j]))/q[i]for i,j,k,l in d['pairs']]
                const2=sum(fc[a]*fc[next(b for b,pair in enumerate(d['pairs'])if set(pair[:2])=={k,l})]for a,(i,j,k,l)in enumerate(d['pairs'])if i==0 and np.array_equal(ix[k]+ix[l],N-1))
                patterns.append((t,wgt,fc,const2))
            self.noise_terms.append((ix,d['pairs'],patterns))
        self.u=dict(u);self.p=dict(p)
    def polygrad(self,X,which='p'):
        d=self.p if which=='p'else self.u;v=np.zeros(len(X));g=np.zeros_like(X)
        for word,c in d.items():
            if not word:v+=c;continue
            vals=[X[:,j]for j in word];v+=c*np.prod(vals,axis=0).real
            for k,j in enumerate(word):
                a=c*np.prod([v for i,v in enumerate(vals)if i!=k],axis=0)if len(word)>1 else c*np.ones(len(X))
                g[:,N-1-j]+=a/2;g[:,j]+=a.conj()/2
        return v,g
    def phi(self,film):
        out=np.zeros(film.shape[1])
        for ix,pairs,patterns in self.noise_terms:
            for t,wgt,fc,const in patterns:
                v=[film[t[i],:,ix[i]]for i in range(4)];r=np.prod(v,axis=0)
                for coeff,(i,j,k,l)in zip(fc,pairs):r-=coeff*v[k]*v[l]
                r+=const;out+=wgt*r.real
        return out
    def check(self,X,rng):
        # analytic conditional Gaussian raw+contractions, with actual detector Wick expectation
        out=np.zeros(len(X))
        for ix,pairs,patterns in self.noise_terms:
            q=K[ix]+mref
            for t,wgt,fc,const in patterns:
                dt=t*.004;mu=[np.exp(-q[i]*dt[i])*X[:,ix[i]]for i in range(4)];d=[-np.exp(-q[i]*(dt[i]+dt[j]))/q[i]for i,j,k,l in pairs]
                r=np.prod(mu,axis=0)
                for coeff,(i,j,k,l)in zip(d,pairs):r+=coeff*mu[k]*mu[l]
                r+=sum(d[a]*d[next(b for b,pair in enumerate(pairs)if set(pair[:2])=={k,l})]for a,(i,j,k,l)in enumerate(pairs)if i==0 and ix[k]+ix[l]==N-1)
                out+=wgt*r.real
        uv,ug=self.polygrad(X,'u');pv,pg=self.polygrad(X)
        assert np.max(abs(out-uv))<1e-14
        e=realnoise(rng,len(X),N);eps=1e-5;fd=(self.polygrad(X+eps*e)[0]-self.polygrad(X-eps*e)[0])/(2*eps)
        assert np.max(abs(fd-dot(pg,e)))<1e-9
        return float(np.max(abs(out-uv))),float(np.max(abs(fd-dot(pg,e))))
def run(seed=202612270626,n=128,h=.001):
    t=time.time();rng=np.random.default_rng(seed);C=RefChain(h);F=RefChain(h/2);W=Dual(C);X,p=sample(rng,n);audit=W.check(X[:8],rng)
    pv,pg=W.polygrad(X);uv,ug=W.polygrad(X,'u');B=-(1+K)*X-M.modes(M.field(X)**3)/6;Cvec=B+(K+mref)*X;static=dot(Cvec,pg)
    out=[];rep=2;steps=round(.016/h);sub=round(.004/h)
    # two independent inner replicas; each +/- antithetic Brownian pair.
    for row,x in enumerate(np.array_split(X,(n+15)//16)):
        x4=np.tile(x,(2*rep,1));Ys=[x4.copy(),x4.copy()];Us=[x4.copy(),x4.copy()];pfilm=[[a.copy()]for a in Ys];ufilm=[[a.copy()]for a in Us]
        def step(j,chain,noise):
            inc=chain.c*noise;Ys[j]=chain.solve(chain.mean_passive(Ys[j])+inc,tol=1e-12);Us[j]=chain.a*Us[j]+inc
        for k in range(steps):
            z1=realnoise(rng,len(x)*rep,N);z2=realnoise(rng,len(x)*rep,N);z1=np.r_[z1,-z1];z2=np.r_[z2,-z2];z=(F.a*F.c*z1+F.c*z2)/C.c
            step(0,C,z);step(1,F,z1);step(1,F,z2)
            if (k+1)%sub==0:
                for j in range(2):pfilm[j].append(Ys[j].copy());ufilm[j].append(Us[j].copy())
        rows=[]
        for j in range(2):
            P=W.phi(np.array(pfilm[j]));U=W.phi(np.array(ufilm[j]));D=(P-U).reshape(2,rep,len(x));raw=P.reshape(2,rep,len(x))
            rows.append(np.stack([D.mean(0).T,raw.mean(0).T],axis=-1)) # n, rep, diff/raw
        out.append(np.stack(rows))
        print('batch',row+1,time.time()-t,flush=True)
    R=np.concatenate(out,axis=1);results=[]
    for l in range(2):
        dif=R[l,:,:,0];res=dif+static[:,None];raw=R[l,:,:,1]
        # Independent conditional replica cross-product unbiased wrt numerical conditionals (not variance across hidden individual noise).
        k=res[:,0]*res[:,1];ku=dif[:,0]*dif[:,1]
        results.append(dict(rpsi_cross_mean=float(k.mean()),rpsi_cross_SE=float(sd(k)/np.sqrt(n)),u_difference_cross_mean=float(ku.mean()),u_difference_cross_SE=float(sd(ku)/np.sqrt(n)),single_replica_RMS=float(np.mean(res*res)**.5),conditional_mean_estimate=float(res.mean()),raw_witness_RMS=float(np.mean(raw*raw)**.5)))
    D=(R[1,:,:,0]+static[:,None]);A=(R[0,:,:,0]+static[:,None]);delta=D[:,0]*D[:,1]-A[:,0]*A[:,1]
    r=dict(scope='actual physical passive Gibbs starts, conditional detector exact, true minus OU numerical paired path, squared dual residual cross replicas; no outward continuum or statistical bound',seed=seed,n=n,rep=rep,proposals=p,h=[h,h/2],audit=audit,u_gamma_RMS=float(np.mean(uv*uv)**.5),psi_RMS=float(np.mean(pv*pv)**.5),grad_psi_RMS=float(np.mean(np.sum(abs(pg)**2,axis=1))**.5),C_grad_RMS=float(np.mean(static*static)**.5),rows=results,paired_cross_delta=float(delta.mean()),paired_cross_delta_SE=float(sd(delta)/np.sqrt(n)),elapsed=time.time()-t)
    (here/'fixed_witness_dual_pilot.json').write_text(json.dumps(r,indent=2)+'\n');np.savez_compressed(here/f'fixed_witness_dual_{seed}.npz',rows=R,static=static,uv=uv,pv=pv,gradient_norm=np.linalg.norm(pg,axis=1));print(r,flush=True)
if __name__=='__main__':run()
