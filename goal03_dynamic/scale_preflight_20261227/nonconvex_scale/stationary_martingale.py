"""Independent fixed-step unbiased invariant control pilot. Exact innovation mean zero.
Separate fit and held draws; no confidence or continuum claim."""
from nonconvex_coupling import *
def run(seed,n,h=.008,r=-1.25,kt=1.2,mt=4.0):
    C=Chain(r,h);rng=np.random.default_rng(seed);start=time.time();k=round(kt/h);m=round(mt/h)
    b=float(C.model.b[0]);shell=C.model.K==9;i0=C.model.i0
    def f(X):
        x=X[:,i0].real-b
        return np.column_stack([x,x*x,np.mean(abs(X[:,shell])**2,axis=1)])
    def controls(X,z):
        x=X[:,i0].real-b;d=C.c[i0]*z[:,i0].real
        # each feature conditionally centered given past; units discrete diffusion increments
        return np.column_stack([d,x*d,x*x*d,np.mean((X[:,shell].conj()*C.c[shell]*z[:,shell]).real,axis=1),np.mean(abs(C.c[shell]*z[:,shell])**2-C.c[shell]**2,axis=1),d*d-C.c[i0]**2])
    X0=C.initial(rng,n);Y=C.initial(rng,n);X=C.prop(X0,rng);tau=np.zeros(n,int);base=f(X0)*0;corr=base.copy();M=np.zeros((n,6))
    for j in range(1,round((mt+10)/h)+1):
        eq=np.all(X==Y,axis=1);tau[(tau==0)&eq]=j
        if k<=j<=m:base+=f(X)/(m-k+1)
        if j>k:corr+=min(1,(j-k)/(m-k+1))*(f(X)-f(Y))
        if j>=m and np.all(tau>0):break
        z=realnoise(rng,n,C.N)
        # deterministic time window ensures exact zero expectation. Include only transitions in base window.
        if k<=j<m:M+=controls(X,z)/((m-k)*h)
        if np.all(tau>0):
            X=C.solve(C.a*X+C.c*z);Y=X.copy()
        else:
            d=C.a*(X-Y)/C.c;norm=np.linalg.norm(d,axis=1);small=(norm<2.5)|(rng.random(n)<.1)
            logratio=-np.sum((z.conj()*d).real,axis=1)-norm**2/2
            meet=small&(np.log(rng.random(n))<np.minimum(0,logratio));e=d/np.maximum(norm,1e-300)[:,None];z2=z.copy();im=small&~meet
            z2[im]-=2*np.sum((z[im].conj()*e[im]).real,axis=1)[:,None]*e[im]
            u1=C.a*X+C.c*z;u2=C.a*Y+C.c*z2;u2[meet]=u1[meet]
            X,Y=np.split(C.solve(np.concatenate([u1,u2])),2);Y[meet]=X[meet]
        if j%round(1/h)==0:print(seed,j*h,int(np.count_nonzero(tau)),time.time()-start,flush=True)
    assert np.all(tau>0) and j>=m
    H=base+corr;np.savez_compressed(here/f'martingale_{seed}.npz',H=H,M=M,base=base,corr=corr,tau=tau,b=b)
    print(seed,'done',n,h,time.time()-start,'correction',corr.mean(0),flush=True)
    return H,M,b
def summary(H):
    n=len(H);mu=H.mean(0);v=mu[1]-((H[:,0].sum())**2-(H[:,0]**2).sum())/(n*(n-1))
    # delta-method SE only; independent row paths
    influence=H[:,1]-2*mu[0]*H[:,0];ratio=v/mu[2]
    rs=(influence-ratio*H[:,2])/mu[2]
    return dict(n=n,mean=mu.tolist(),SE=(H.std(0,ddof=1)/np.sqrt(n)).tolist(),connected_S0=float(v),S0_SE=float(influence.std(ddof=1)/np.sqrt(n)),ratio=float(ratio),ratio_SE=float(rs.std(ddof=1)/np.sqrt(n)),xi_over_L=float(np.sqrt(max(0,ratio-1))/(2*np.pi)))
def fit(H,M):
    A=M-M.mean(0);B=H-H.mean(0);scale=A.std(0,ddof=1);A=A/scale
    # modest predeclared ridge; fit uses no held paths
    return np.linalg.solve(A.T@A+2*np.eye(A.shape[1]),A.T@B)/scale[:,None]
if __name__=='__main__':
    h=.008;H,M,b=run(202612270572,24,h)
    P=fit(H,M);J,N,b=run(202612270573,32,h)
    out=dict(scope='fixed implicit numerical chain; independent fitted Gaussian martingale zero-mean control on unbiased invariant estimator; no actual continuum or confidence certificate',h=h,b=b,train_seed=202612270572,held_seed=202612270573,coeff=P.tolist(),train=summary(H),train_cv=summary(H-M@P),held=summary(J),held_cv=summary(J-N@P),held_mean_control=N.mean(0).tolist())
    (here/'stationary_martingale.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
