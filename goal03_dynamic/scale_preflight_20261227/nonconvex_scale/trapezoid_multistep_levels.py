"""Matched physical lag .008; paired h=.004/.002 kernels, four fine substeps.
Exact shared OU innovations and OU reference accumulation across block."""
from trapezoid_kernel import TrapChain,step_trap
from orbit_ou_reward import *
def run(seed=202612270589,n=16,lag=.008,h=.004,r=-1.25,kt=1.6,mt=3.6):
    C=TrapChain(r,h);F=TrapChain(r,h/2);R=Chain(r,lag);W=Rewards(R);rng=np.random.default_rng(seed);start=time.time();k=round(kt/lag);m=round(mt/lag);nc=round(lag/h)
    assert abs(nc*h-lag)<1e-14
    def block(X,Y,XF,YF):
        U=X.copy();V=Y.copy();UF=XF.copy();VF=YF.copy()
        for _ in range(nc):
            z1=realnoise(rng,n,C.N);z2=realnoise(rng,n,C.N);z=(F.a*F.c*z1+F.c*z2)/C.c
            Xn,Yn,u,v=step_trap(C,X,Y,z,rng);U=C.a*U+u-C.a*X;V=C.a*V+v-C.a*Y
            Xm,Ym,u1,v1=step_trap(F,XF,YF,z1,rng);UF=F.a*UF+u1-F.a*XF;VF=F.a*VF+v1-F.a*YF
            XFn,YFn,u2,v2=step_trap(F,Xm,Ym,z2,rng);UF=F.a*UF+u2-F.a*Xm;VF=F.a*VF+v2-F.a*Ym
            X,Y,XF,YF=Xn,Yn,XFn,YFn
        return X,Y,XF,YF,U,V,UF,VF
    X=C.initial(rng,n);Y=C.initial(rng,n);XF=X.copy();YF=Y.copy()
    # Advance X only by one physical block, using nested innovations
    for _ in range(nc):
        z1=realnoise(rng,n,C.N);z2=realnoise(rng,n,C.N);z=(F.a*F.c*z1+F.c*z2)/C.c
        X=C.solve(C.mean(X)+C.c*z);XF=F.solve(F.mean(XF)+F.c*z1);XF=F.solve(F.mean(XF)+F.c*z2)
    tau=np.zeros((2,n),int);base=np.zeros((2,n,20));corr=base.copy()
    for j in range(1,round((mt+10)/lag)+1):
        for i,(u,v) in enumerate([(X,Y),(XF,YF)]):tau[i,(tau[i]==0)&np.all(u==v,axis=1)]=j
        if j>m and np.all(tau>0):break
        Xn,Yn,XFn,YFn,U,V,UF,VF=block(X,Y,XF,YF)
        assert np.max(abs((UF-R.a*XF)-(U-R.a*X)))<1e-12
        for i,(u,v,un,vn,uu,vv) in enumerate([(X,Y,Xn,Yn,U,V),(XF,YF,XFn,YFn,UF,VF)]):
            if k<=j<=m:base[i]+=W.reward(u,un,uu)/(m-k+1)
            if j>k and not np.all(tau[i]>0):corr[i]+=min(1,(j-k)/(m-k+1))*(W.reward(u,un,uu)-W.reward(v,vn,vv))
        X,Y,XF,YF=Xn,Yn,XFn,YFn
        if j%round(1/lag)==0:print(seed,j*lag,np.count_nonzero(tau,axis=1).tolist(),time.time()-start,flush=True)
    assert np.all(tau>0) and j>m
    H=base+corr;D=H[1]-H[0];np.savez_compressed(here/f'trapezoid_multistep_{seed}.npz',H=H,base=base,corr=corr,tau=tau)
    out=dict(scope='paired invariant rewards for row-local numerical kernels; equal fixed lag .008; no continuum certificate',seed=seed,n=n,h_coarse=h,h_fine=h/2,lag=lag,r=r,tau=tau.tolist(),mean=H.mean(1).reshape(2,4,5).tolist(),SE=(H.std(1,ddof=1)/np.sqrt(n)).reshape(2,4,5).tolist(),delta=D.mean(0).reshape(4,5).tolist(),delta_SE=(D.std(0,ddof=1)/np.sqrt(n)).reshape(4,5).tolist(),elapsed=time.time()-start)
    (here/'trapezoid_multistep_levels.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
if __name__=='__main__':run()
