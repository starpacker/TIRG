"""R5 fixed h0 matched physical lag .016 paired symmetric split stationary static test.
No continuum or external-field change."""
from strang_passive_kernel import *
def step(C,X,Y,z,rng):
    mx=C.mean(X);u1=mx+C.c*z
    if np.all(X==Y):
        Xn=C.half(C.solve(u1));return Xn,Xn.copy()
    my=C.mean(Y);d=(mx-my)/C.c;norm=np.linalg.norm(d,axis=1);small=(norm<2.5)|(rng.random(len(X))<.1)
    meet=small&(np.log(rng.random(len(X)))<np.minimum(0,-np.sum((z.conj()*d).real,axis=1)-norm**2/2))
    e=d/np.maximum(norm,1e-300)[:,None];z2=z.copy();im=small&~meet;z2[im]-=2*np.sum((z[im].conj()*e[im]).real,axis=1)[:,None]*e[im]
    u2=my+C.c*z2;u2[meet]=u1[meet]
    Xn,Yn=np.split(C.half(C.solve(np.concatenate([u1,u2]))),2);Yn[meet]=Xn[meet];return Xn,Yn
def run(seed=202612270601,n=20,h=.004,lag=.016,r=-1.,kt=1.6,mt=4.):
    C=StrangChain(5,r,h);F=StrangChain(5,r,h/2);rng=np.random.default_rng(seed);start=time.time();k=round(kt/lag);m=round(mt/lag);nc=round(lag/h)
    i0=C.model.i0;sh=C.model.K==9;b=C.model.b[0]
    def obs(X):
        z=X[:,i0].real-b;return np.column_stack([z,z*z,np.mean(abs(X[:,sh])**2,axis=1)])
    def noise():
        z1=realnoise(rng,n,C.N);z2=realnoise(rng,n,C.N);return z1,z2,(F.a*F.c*z1+F.c*z2)/C.c
    X=C.initial(rng,n);Y=C.initial(rng,n);XF=X.copy();YF=Y.copy()
    for _ in range(nc):
        z1,z2,z=noise();X=C.half(C.solve(C.mean(X)+C.c*z))
        XF=F.half(F.solve(F.mean(XF)+F.c*z1));XF=F.half(F.solve(F.mean(XF)+F.c*z2))
    tau=np.zeros((2,n),int);base=np.zeros((2,n,3));corr=base.copy()
    for j in range(1,round((mt+12)/lag)+1):
        for i,(u,v) in enumerate([(X,Y),(XF,YF)]):
            tau[i,(tau[i]==0)&np.all(u==v,axis=1)]=j
            if k<=j<=m:base[i]+=obs(u)/(m-k+1)
            if j>k and not np.all(tau[i]>0):corr[i]+=min(1,(j-k)/(m-k+1))*(obs(u)-obs(v))
        if j>=m and np.all(tau>0):break
        for _ in range(nc):
            z1,z2,z=noise();X,Y=step(C,X,Y,z,rng);XF,YF=step(F,XF,YF,z1,rng);XF,YF=step(F,XF,YF,z2,rng)
        if j%round(1/lag)==0:print(seed,j*lag,np.count_nonzero(tau,axis=1).tolist(),time.time()-start,flush=True)
    assert np.all(tau>0) and j>=m
    H=base+corr;D=H[1]-H[0]
    def stat(A):
        m=len(A);mu=A.mean(0);v=mu[1]-((A[:,0].sum())**2-(A[:,0]**2).sum())/(m*(m-1));q=v/mu[2];return np.array([v,mu[2],q,np.sqrt(max(0,q-1))/(2*np.pi)])
    st=np.array([stat(a)for a in H]);J=np.array([stat(np.delete(H[1],i,axis=0))-stat(np.delete(H[0],i,axis=0))for i in range(n)]);se=np.sqrt((n-1)/n*np.sum((J-J.mean(0))**2,axis=0))
    out=dict(scope='paired fixed numerical invariant stationary moments under symmetric tamed active/passive trapezoid; no numerical continuum constant nor physical match',seed=seed,n=n,r=r,h_coarse=h,h_fine=h/2,physical_lag=lag,tau=tau.tolist(),mean=H.mean(1).tolist(),SE=(H.std(1,ddof=1)/np.sqrt(n)).tolist(),delta_mean=D.mean(0).tolist(),delta_SE=(D.std(0,ddof=1)/np.sqrt(n)).tolist(),stats=st.tolist(),paired_stats_delta=(st[1]-st[0]).tolist(),paired_jackknife_SE=se.tolist(),elapsed=time.time()-start)
    np.savez_compressed(here/f'strang_R5_pair_{seed}.npz',H=H,base=base,corr=corr,tau=tau);(here/'strang_R5_paired_static.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
if __name__=='__main__':run()
