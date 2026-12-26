"""Exact stationary control on the repaired numerical kernel, train/held split.
Generic Wick eigenpolynomials; use lag correction on the controls themselves."""
from orbit_ou_reward import *
class Polys:
    def __init__(self,C):
        self.C=C;orb,orig=group_orbit(C.model);self.ix=orb;self.q=C.q[orig];self.q0=C.q[C.model.i0];self.v0=1/self.q0
        # independently frozen basis; all true OU eigenfunctions in real Fourier coordinates
        self.rates=np.array([self.q0*j for j in range(1,5)]+[2*self.q[i]for i in range(3)]+[4*self.q[i]for i in range(3)]+[2*(self.q[i]+self.q[j])for i,j in [(0,1),(0,2),(1,2)]]+[self.q[2]+self.q[0]+2*self.q[1],self.q[0]+self.q[1]+self.q[3]]+[self.q0+2*self.q[i]for i in range(3)]+[2*self.q0+2*self.q[i]for i in range(3)]+[self.q0+self.q[2]+self.q[0]+2*self.q[1],self.q0+self.q[0]+self.q[1]+self.q[3]])
        self.loss=-np.expm1(-self.rates*C.h)
    def vals(self,X):
        z=X[:,self.C.model.i0].real;v=self.v0;z2=z*z-v
        a,b,c,l=np.moveaxis(X[...,self.ix],-1,0)
        P=[abs(y)**2-1/self.q[i]for i,y in enumerate([a,b,c])]
        Q=[abs(y)**4-4*abs(y)**2/self.q[i]+2/self.q[i]**2 for i,y in enumerate([a,b,c])]
        E=[p.mean(1)for p in P];F=[q.mean(1)for q in Q]
        pair=[(P[i]*P[j]).mean(1)for i,j in [(0,1),(0,2),(1,2)]]
        A=(c*a*b.conj()**2).real.mean(1);B=(a*b*l).real.mean(1)
        out=np.column_stack([z,z2,z**3-3*v*z,z**4-6*v*z*z+3*v*v,*E,*F,*pair,A,B,*[z*e for e in E],*[z2*e for e in E],z*A,z*B])
        assert out.shape[1]==len(self.rates)
        return out
    def ctrl(self,X,Y,U):
        return self.vals(Y)-self.vals(U)-self.loss*self.vals(X)
def run(seed,n,h=.008,r=-1.25,kt=1.2,mt=4.0):
    C=Chain(r,h);W=Rewards(C);P=Polys(C);rng=np.random.default_rng(seed);start=time.time();k=round(kt/h);m=round(mt/h)
    X0=C.initial(rng,n);Y=C.initial(rng,n);X=C.prop(X0,rng);tau=np.zeros(n,int);base=np.zeros((n,5));corr=base.copy();M=np.zeros((n,len(P.rates)));MC=M.copy()
    for j in range(1,round((mt+10)/h)+1):
        tau[(tau==0)&np.all(X==Y,axis=1)]=j
        if j>m and np.all(tau>0):break
        if np.all(tau>0):
            u1=C.a*X+C.c*realnoise(rng,n,C.N);Xn=C.solve(u1);Yn=Xn.copy();u2=u1
        else:Xn,Yn,u1,u2=pair(C,X,Y,rng)
        if k<=j<=m:
            base+=W.reward(X,Xn,u1)[:,15:]/(m-k+1);M+=P.ctrl(X,Xn,u1)/(m-k+1)
        if j>k and not np.all(tau>0):
            w=min(1,(j-k)/(m-k+1))
            corr+=w*(W.reward(X,Xn,u1)[:,15:]-W.reward(Y,Yn,u2)[:,15:])
            MC+=w*(P.ctrl(X,Xn,u1)-P.ctrl(Y,Yn,u2))
        X,Y=Xn,Yn
        if j%round(1/h)==0:print(seed,j*h,np.count_nonzero(tau),time.time()-start,flush=True)
    assert np.all(tau>0) and j>m
    H=base+corr;M+=MC;np.savez_compressed(here/f'poly_control_{seed}.npz',H=H,M=M,base=base,corr=corr,MC=MC,tau=tau)
    print(seed,'done',time.time()-start,flush=True);return H,M
def fit(H,M):
    scale=M.std(0,ddof=1);A=(M-M.mean(0))/scale;B=H-H.mean(0)
    # stronger ridge due 23 variables, fixed before held
    return np.linalg.solve(A.T@A+12*np.eye(A.shape[1]),A.T@B)/scale[:,None]
if __name__=='__main__':
    H,M=run(202612270582,40);P=fit(H,M);J,N=run(202612270583,32)
    def sm(A):return dict(mean=A.mean(0).tolist(),SE=(A.std(0,ddof=1)/np.sqrt(len(A))).tolist())
    out=dict(scope='exact stationary lag-corrected zero-mean polynomial controls, repaired implicit fixed-step; independent train/held not physical continuum',tr_seed=202612270582,held_seed=202612270583,h=.008,features=23,coeff=P.tolist(),train=sm(H),train_cv=sm(H-M@P),held=sm(J),held_cv=sm(J-N@P),held_var_gain=(J.var(0,ddof=1)/(J-N@P).var(0,ddof=1)).tolist(),held_control_mean=N.mean(0).tolist())
    (here/'stationary_polynomial_control.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
