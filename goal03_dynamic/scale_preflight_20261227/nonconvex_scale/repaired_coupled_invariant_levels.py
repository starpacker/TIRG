"""Fixed-step two-level unbiased invariant comparison with common exact OU innovations.
Both lag chains use physical coarse lag; no continuum error bound."""
from stationary_martingale import *
def propagate(C,X,Y,z,rng):
    if np.all(X==Y):
        X=C.solve(C.a*X+C.c*z);return X,X.copy()
    d=C.a*(X-Y)/C.c;norm=np.linalg.norm(d,axis=1);small=(norm<2.5)|(rng.random(len(X))<.1)
    logratio=-np.sum((z.conj()*d).real,axis=1)-norm**2/2
    meet=small&(np.log(rng.random(len(X)))<np.minimum(0,logratio));e=d/np.maximum(norm,1e-300)[:,None];z2=z.copy();im=small&~meet
    z2[im]-=2*np.sum((z[im].conj()*e[im]).real,axis=1)[:,None]*e[im]
    u1=C.a*X+C.c*z;u2=C.a*Y+C.c*z2;u2[meet]=u1[meet]
    X,Y=np.split(C.solve(np.concatenate([u1,u2])),2);Y[meet]=X[meet];return X,Y
def runlevel(seed=202612270578,n=16,h=.008,r=-1.25,kt=1.4,mt=3.4):
    C=Chain(r,h);F=Chain(r,h/2);rng=np.random.default_rng(seed);start=time.time();k=round(kt/h);m=round(mt/h)
    b=float(C.model.b[0]);shell=C.model.K==9;i0=C.model.i0
    def obs(X):
        x=X[:,i0].real-b
        return np.column_stack([x,x*x,np.mean(abs(X[:,shell])**2,axis=1)])
    def ctrl(D,X,z):
        x=X[:,i0].real-b;d=D.c[i0]*z[:,i0].real
        return np.column_stack([d,x*d,x*x*d,np.mean((X[:,shell].conj()*D.c[shell]*z[:,shell]).real,axis=1),np.mean(abs(D.c[shell]*z[:,shell])**2-D.c[shell]**2,axis=1),d*d-D.c[i0]**2])
    def noise():
        z1=realnoise(rng,n,C.N);z2=realnoise(rng,n,C.N);return z1,z2,(F.a*F.c*z1+F.c*z2)/C.c
    X=C.initial(rng,n);Y=C.initial(rng,n);XF=X.copy();YF=Y.copy();z1,z2,z=noise()
    X=C.solve(C.a*X+C.c*z);XF=F.solve(F.a*XF+F.c*z1);XF=F.solve(F.a*XF+F.c*z2)
    tau=np.zeros((2,n),int);base=np.zeros((2,n,3));corr=base.copy();M=np.zeros((2,n,6))
    for j in range(1,round((mt+10)/h)+1):
        for q,(u,v) in enumerate([(X,Y),(XF,YF)]):
            eq=np.all(u==v,axis=1);tau[q,(tau[q]==0)&eq]=j
            if k<=j<=m:base[q]+=obs(u)/(m-k+1)
            if j>k:corr[q]+=min(1,(j-k)/(m-k+1))*(obs(u)-obs(v))
        if j>=m and np.all(tau>0):break
        z1,z2,z=noise()
        if k<=j<m:
            M[0]+=ctrl(C,X,z)/((m-k)*h);M[1]+=ctrl(F,XF,z1)/((m-k)*h)
        X,Y=propagate(C,X,Y,z,rng)
        XF,YF=propagate(F,XF,YF,z1,rng)
        if k<=j<m:M[1]+=ctrl(F,XF,z2)/((m-k)*h)
        XF,YF=propagate(F,XF,YF,z2,rng)
        if j%round(1/h)==0:print(seed,j*h,np.count_nonzero(tau,axis=1).tolist(),time.time()-start,flush=True)
    assert np.all(tau>0) and j>=m
    H=base+corr;P=np.array(json.loads((here/'stationary_martingale.json').read_text())['coeff'])
    HC=H-M@P;np.savez_compressed(here/f'repaired_coupled_levels_{seed}.npz',H=H,M=M,HC=HC,base=base,corr=corr,tau=tau,b=b)
    def delta(A):
        v=A[1]-A[0];return dict(mean=v.mean(0).tolist(),SE=(v.std(0,ddof=1)/np.sqrt(n)).tolist(),variance=v.var(0,ddof=1).tolist())
    out=dict(scope='paired unbiased invariant difference of two fixed implicit numerical kernels, not continuum',seed=seed,h_coarse=h,h_fine=h/2,n=n,tau=tau.tolist(),elapsed=time.time()-start,coarse=summary(H[0]),fine=summary(H[1]),coarse_cv=summary(HC[0]),fine_cv=summary(HC[1]),delta=delta(H),delta_cv=delta(HC))
    (here/'repaired_coupled_invariant_levels.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
if __name__=='__main__':runlevel()
