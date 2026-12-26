"""Original 257-mode active implicit exponential Markov transition with lag-one maximal coupling.
Exact-form discrete unbiased estimator; finite-step numerical development only.
"""
from active_calibration import Model,realnoise
import numpy as np,json,time
from pathlib import Path
here=Path(__file__).resolve().parent
class Chain:
    def __init__(self,r=-1.25,h=.008):
        self.model=Model(4,[r],1);self.q=self.model.q[0,0];self.h=h;self.r=r
        self.a=np.exp(-self.q*h);self.beta=-np.expm1(-self.q*h)/self.q;self.c=np.sqrt(-np.expm1(-2*self.q*h)/self.q)
        self.A=self.a/self.beta;self.N=len(self.q)
        # certified L at r=-1.25, effective C=94.2734975875; extend r by scalar.
        self.L=22.19091137909+(-r-1.25)
        self.alpha=self.A.min()-self.L;assert self.alpha>0
        self.it=0;self.maxres=0.
    def D(self,Y):return self.model.drift_defect(Y[None])[0]
    def solve(self,base,tol=None):
        # Freeze each row at its own first accepted residual. No other row,
        # coupling partner, or vector batch size may change its iteration count.
        if tol is None:tol=self.h**3
        base=np.asarray(base);Y=base.copy();pending=np.arange(len(Y));stepcounts=np.zeros(len(Y),int)
        for it in range(40):
            if not len(pending):break
            Z=base[pending]+self.beta*self.D(Y[pending])
            err=np.linalg.norm(Z-Y[pending],axis=-1)
            done=err<tol
            stepcounts[pending[done]]=it+1
            Y[pending[~done]]=Z[~done]
            pending=pending[~done]
        # Deterministic per-preimage fallback with its own radius and steps.
        for i in pending:
            rhs=base[i]/self.beta;R=float(np.linalg.norm(rhs)/self.alpha)+1.
            K=self.model.K;u=self.model.u;g=self.model.g
            L=(self.A.max()+abs(self.r)+K.max()+2*g*np.sqrt(K.max()*K.sum())*R+u*self.N*R*R/2)*1.01
            step=self.alpha/(L*L)
            def proj(y):return y*min(1.,R/max(np.linalg.norm(y),1e-300))
            y=proj(Y[i]);it=40
            while True:
                res=y-base[i]-self.beta*self.D(y[None])[0]
                if np.linalg.norm(res)<tol:break
                y=proj(y-step*res/self.beta);it+=1
            Y[i]=y;stepcounts[i]=it+1
        res=float(np.max(np.linalg.norm(Y-base-self.beta*self.D(Y),axis=-1)))
        assert res<tol
        self.it=max(self.it,int(stepcounts.max()));self.maxres=max(self.maxres,res)
        return Y
    def initial(self,rng,n,mixture=False):
        X=realnoise(rng,n,self.N)/np.sqrt(self.q)
        signs=np.where(rng.random(n)<.5,-1.,1.) if mixture else np.ones(n)
        X[:,self.model.i0]+=self.model.b[0]*signs
        return X
    def prop(self,X,rng):
        return self.solve(self.a*X+self.c*realnoise(rng,len(X),self.N))
    def pair(self,X,Y,rng,threshold=2.5):
        z=realnoise(rng,len(X),self.N);d=(self.a*(X-Y))/self.c;norm=np.linalg.norm(d,axis=-1)
        small=(norm<threshold)|(rng.random(len(X))<.1);u=np.log(rng.random(len(X)))
        logratio=-np.sum((z.conj()*d).real,axis=-1)-norm**2/2
        meet=small&(u<np.minimum(0,logratio))
        e=d/np.maximum(norm,1e-300)[:,None]
        z2=z.copy()
        im=small&~meet
        z2[im]-=2*np.sum((z[im].conj()*e[im]).real,axis=1)[:,None]*e[im]
        u1=self.a*X+self.c*z;u2=self.a*Y+self.c*z2;u2[meet]=u1[meet]
        # root iteration is deterministic function of preimage, not dependent on old field
        all=self.solve(np.concatenate([u1,u2],axis=0));Xn,Yn=np.split(all,2)
        Yn[meet]=Xn[meet]
        return Xn,Yn,meet,norm
    def f(self,X):
        x=X[:,self.model.i0].real
        return np.column_stack([x,x*x,np.mean(abs(X[:,self.model.K==9])**2,axis=1),np.mean(abs(X[:,self.model.K==18])**2,axis=1),np.sum(abs(X)**2,axis=1)])

def run(seed,n=12,r=-1.25,h=.008,mixture=False,max_time=10,k_time=1.):
    C=Chain(r,h);rng=np.random.default_rng(seed);start=time.time()
    X0=C.initial(rng,n,mixture);Y=C.initial(rng,n,mixture);X=C.prop(X0,rng)
    tau=np.zeros(n,int);H=C.f(X0).copy();Hk=np.zeros_like(H);k=round(k_time/h)
    traj=[]
    for j in range(1,round(max_time/h)+1):
        # X_j against Y_{j-1}; retain base f(X_k), then lag-one corrections after k.
        eq=np.all(X==Y,axis=1);new=(tau==0)&eq;tau[new]=j
        diff=C.f(X)-C.f(Y)
        H+=diff
        if j==k:Hk=C.f(X)
        if j>k:Hk+=diff
        if j>=k and np.all(tau>0):break
        if j%round(.5/h)==0:
            traj.append([j*h,int(np.count_nonzero(tau)),float(np.mean(np.linalg.norm(X-Y,axis=1)))])
            print(seed,mixture,traj[-1],time.time()-start,flush=True)
        # once met, continue a single chain to k; before k must preserve marginal
        X,Y,met,dist=C.pair(X,Y,rng)
    completed=np.all(tau>0)
    out=dict(scope='implicit nonconvex fixed-step maximal Gaussian coupling development; lag-one unbiased estimator only if every trajectory met; no continuum or quantitative CI',seed=seed,r=r,h=h,mixture=mixture,n=n,k_time=k_time,max_time=max_time,completed=bool(completed),tau_steps=tau.tolist(),met=int(np.count_nonzero(tau)),meeting_mean_time=float(tau.mean()*h)if completed else None,diagnostic_trajectory=traj,itmax=C.it,resmax=C.maxres,alpha=float(C.alpha),L=C.L,elapsed=time.time()-start)
    if completed:
        out.update(H0_mean=H.mean(0).tolist(),H0_SE=(H.std(0,ddof=1)/np.sqrt(n)).tolist(),Hk_mean=Hk.mean(0).tolist(),Hk_SE=(Hk.std(0,ddof=1)/np.sqrt(n)).tolist())
    np.savez_compressed(here/f'coupling_{seed}.npz',tau=tau,H=H,Hk=Hk);print(json.dumps(out),flush=True);return out
if __name__=='__main__':
    out=[]
    for seed,mix in [(202612270565,False),(202612270566,True)]:
        out.append(run(seed,8,-1.25,.008,mix,8.,1.));(here/'nonconvex_coupling.json').write_text(json.dumps(out,indent=2)+'\n')
