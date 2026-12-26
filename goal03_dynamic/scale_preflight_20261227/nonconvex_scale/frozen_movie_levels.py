"""Frozen non-additive five-frame witness, paired corrected trapezoid kernels.
Equal rescaled frame .004, development SNR only. Stationary lag correction over whole film."""
from frozen_movie_control import *
def run(seed=202612270592,n=16,frame=.004,h=.004,r=-1.25,kt=1.6,mt=3.2):
    C=TrapChain(r,h);F=TrapChain(r,h/2);R=Chain(r,frame);W=FrozenMovie(R,frame);rng=np.random.default_rng(seed);start=time.time();k=round(kt/frame);m=round(mt/frame)
    assert h==frame
    def block(X,Y,XF,YF):
        z1=realnoise(rng,n,C.N);z2=realnoise(rng,n,C.N);z=(F.a*F.c*z1+F.c*z2)/C.c
        Xn,Yn,U,V=step_trap(C,X,Y,z,rng)
        Xm,Ym,U1,V1=step_trap(F,XF,YF,z1,rng);XFn,YFn,U2,V2=step_trap(F,Xm,Ym,z2,rng)
        UF=F.a*U1+U2-F.a*Xm;VF=F.a*V1+V2-F.a*Ym
        assert np.max(abs((UF-R.a*XF)-(U-R.a*X)))<1e-12
        return Xn,Yn,XFn,YFn,U-R.a*X,V-R.a*Y,UF-R.a*XF,VF-R.a*YF
    X0=C.initial(rng,n);Y=C.initial(rng,n);XF0=X0.copy();YF=Y.copy();z1=realnoise(rng,n,C.N);z2=realnoise(rng,n,C.N);z=(F.a*F.c*z1+F.c*z2)/C.c
    X=C.solve(C.mean(X0)+C.c*z);XF=F.solve(F.mean(XF0)+F.c*z1);XF=F.solve(F.mean(XF)+F.c*z2)
    xs=[[X0.copy(),X.copy()],[XF0.copy(),XF.copy()]];ys=[[Y.copy()],[YF.copy()]];ux=[[None],[None]];uy=[[],[]];tau=np.zeros((2,n),int)
    for j in range(1,round((mt+10)/frame)+1):
        for i,(u,v) in enumerate([(X,Y),(XF,YF)]):tau[i,(tau[i]==0)&np.all(u==v,axis=1)]=j
        if np.all(tau>0) and j>=max(m,int(tau.max()))+4:break
        X,Y,XF,YF,U,V,UF,VF=block(X,Y,XF,YF)
        for i,(a,b,c,d) in enumerate([(X,Y,U,V),(XF,YF,UF,VF)]):
            xs[i].append(a.copy());ys[i].append(b.copy());ux[i].append(c.copy());uy[i].append(d.copy())
        if j%round(1/frame)==0:print(seed,j*frame,np.count_nonzero(tau,axis=1).tolist(),time.time()-start,flush=True)
    assert np.all(tau>0) and j>=max(m,int(tau.max()))+4
    def reward(A,eta,j,eps):
        phys=np.stack(A[j:j+5]);U=[A[j]]
        for v in eta[j:j+4]:U.append(R.a*U[-1]+v)
        return np.c_[W.control(phys,np.stack(U)),W.observe(phys,eps)]
    base=np.zeros((2,n,5));corr=base.copy()
    for j in range(k,max(m+1,int(tau.max()))):
        eps=realnoise(rng,n*5,C.N).reshape(5,n,C.N)
        for i in range(2):
            if j<=m:base[i]+=reward(xs[i],ux[i],j,eps)/(m-k+1)
            if j>k and j<int(tau[i].max()):
                corr[i]+=min(1,(j-k)/(m-k+1))*(reward(xs[i],ux[i],j,eps)-reward(ys[i],uy[i],j-1,eps))
    H=base+corr;D=H[1]-H[0];mu=H.mean(1);se=H.std(1,ddof=1)/np.sqrt(n)
    out=dict(scope='fixed frozen full-movie A witness; exact stationary OU polynomial correction and original-camera (nonorbit) second moment; development frame/SNR, no continuum or KL certificate',seed=seed,n=n,frame=frame,h_coarse=h,h_fine=h/2,weights=W.weights,tau=tau.tolist(),columns=['raw_fixed','raw_orbit','whole_OU_fixed','whole_OU_orbit','original_Wick_observed_second'],mean=mu.tolist(),SE=se.tolist(),marginal_variance_gain=((se[:,0,None]/se[:,:4])**2).tolist(),delta=D.mean(0).tolist(),delta_SE=(D.std(0,ddof=1)/np.sqrt(n)).tolist(),elapsed=time.time()-start)
    assert np.all(mu[:,4]>0)
    np.savez_compressed(here/f'frozen_movie_levels_{seed}.npz',H=H,base=base,corr=corr,tau=tau)
    (here/'frozen_movie_levels.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
if __name__=='__main__':run()
