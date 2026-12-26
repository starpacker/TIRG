"""Reversible auxiliary Gibbs control, NOT a change to physical external field.
Exact-in-law rejection envelope and Metropolis adjustment. Floating numerical pilot."""
from orbit_ou_reward import *
class Ref:
    def __init__(self,C,H=4.2):
        self.C=C;self.H=H;self.m=1.5;self.b=H/self.m
        self.cap=1.5*(self.m-C.r)**2/C.model.u
        self.total=0;self.accepted=0;self.proposed=0
    def pot(self,X):
        f=self.C.model.field(X)
        return .5*np.sum((self.C.model.K+self.C.r)*abs(X)**2,axis=1)+self.C.model.u*np.mean(f**4,axis=(-3,-2,-1))/24-self.H*X[:,self.C.model.i0].real
    def sample(self,rng,n):
        got=[];N=self.C.N;K=self.C.model.K;u=self.C.model.u
        while sum(len(y)for y in got)<n:
            X=realnoise(rng,512,N)/np.sqrt(K+self.m);X[:,self.C.model.i0]+=self.b
            F=self.C.model.field(X)
            logw=(self.m-self.C.r)*np.sum(abs(X)**2,axis=1)/2-u*np.mean(F**4,axis=(-3,-2,-1))/24
            assert np.max(logw)<=self.cap+1e-10
            keep=np.log(rng.random(len(X)))<logw-self.cap
            got.append(X[keep]);self.total+=len(X)
        return np.concatenate(got)[:n]
    def D(self,X):
        C=self.C;F=C.model.field(X);D=(C.model.m[0]-C.r)*X-C.model.u*C.model.modes(F**3)/6;D[:,C.model.i0]+=self.H
        return D
    def step(self,X,z,rng):
        C=self.C;U=C.a*X+C.c*z;Y=U+C.beta*self.D(X)
        reverse=(X-C.a*Y-C.beta*self.D(Y))/C.c
        lr=self.pot(X)-self.pot(Y)+.5*np.sum(abs(z)**2-abs(reverse)**2,axis=1)
        ok=np.log(rng.random(len(X)))<np.minimum(0,lr);self.accepted+=int(ok.sum());self.proposed+=len(X)
        Y[~ok]=X[~ok]
        return Y,U
def run(seed=202612270580,n=16,h=.008,r=-1.25,kt=1.2,mt=4.0):
    C=Chain(r,h);W=Rewards(C);R=Ref(C);rng=np.random.default_rng(seed);start=time.time();k=round(kt/h);m=round(mt/h)
    ref=R.sample(rng,n);print('reference accepted',n,'from',R.total,'seconds',time.time()-start,flush=True)
    X0=C.initial(rng,n);Y=C.initial(rng,n);X=C.prop(X0,rng);tau=np.zeros(n,int);base=np.zeros((n,20));corr=base.copy();refreward=base.copy()
    for j in range(1,round((mt+10)/h)+1):
        eq=np.all(X==Y,axis=1);tau[(tau==0)&eq]=j
        if j>m and np.all(tau>0):break
        z=realnoise(rng,n,C.N);u1=C.a*X+C.c*z
        if np.all(tau>0):Xn=C.solve(u1);Yn=Xn.copy();u2=u1
        else:
            d=C.a*(X-Y)/C.c;norm=np.linalg.norm(d,axis=1);small=(norm<2.5)|(rng.random(n)<.1);logratio=-np.sum((z.conj()*d).real,axis=1)-norm**2/2;meet=small&(np.log(rng.random(n))<np.minimum(0,logratio));e=d/np.maximum(norm,1e-300)[:,None];z2=z.copy();im=small&~meet;z2[im]-=2*np.sum((z[im].conj()*e[im]).real,axis=1)[:,None]*e[im]
            u2=C.a*Y+C.c*z2;u2[meet]=u1[meet]
            Xn,Yn=np.split(C.solve(np.concatenate([u1,u2])),2);Yn[meet]=Xn[meet]
        rn,ru=R.step(ref,z,rng)
        if k<=j<=m:
            base+=W.reward(X,Xn,u1)/(m-k+1);refreward+=W.reward(ref,rn,ru)/(m-k+1)
        if j>k and not np.all(tau>0):
            corr+=min(1,(j-k)/(m-k+1))*(W.reward(X,Xn,u1)-W.reward(Y,Yn,u2))
        X,Y,ref=Xn,Yn,rn
        if j%round(1/h)==0:print(seed,j*h,np.count_nonzero(tau),R.accepted/R.proposed,time.time()-start,flush=True)
    assert np.all(tau>0) and j>m
    H=base+corr;J=H-refreward;np.savez_compressed(here/f'tilted_reference_{seed}.npz',H=H,J=J,ref=refreward,corr=corr,tau=tau)
    mu=H.mean(0);se=H.std(0,ddof=1)/np.sqrt(n);sec=J.std(0,ddof=1)/np.sqrt(n)
    out=dict(scope='auxiliary reversible Gibbs reference with fixed source H=4.2, not physical model alteration; row-local active numerical chain; exact algorithmic control identity; floating pilot',seed=seed,n=n,h=h,r=r,tau=tau.tolist(),ref_H=R.H,ref_rejection_proposals=R.total,ref_MH_accept=R.accepted/R.proposed,raw_mean=mu.reshape(4,5).tolist(),raw_SE=se.reshape(4,5).tolist(),reference_mean=refreward.mean(0).reshape(4,5).tolist(),controlled_mean=J.mean(0).reshape(4,5).tolist(),controlled_SE=sec.reshape(4,5).tolist(),variance_gain=((se/sec)**2).reshape(4,5).tolist(),elapsed=time.time()-start)
    (here/'tilted_reference_control.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
if __name__=='__main__':run()
