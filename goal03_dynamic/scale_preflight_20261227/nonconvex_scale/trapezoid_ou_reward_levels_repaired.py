"""Paired fixed-kernel stationary reward difference, exactly same physical lag .008.
Coarse one step, fine two coupled OU steps. No continuum claim."""
from orbit_ou_reward import *
from trapezoid_kernel import TrapChain,step_trap
def step(C,X,Y,z,rng):
    u1=C.a*X+C.c*z
    if np.all(X==Y):
        Xn=C.solve(u1);return Xn,Xn.copy(),u1,u1
    d=C.a*(X-Y)/C.c;norm=np.linalg.norm(d,axis=1);small=(norm<2.5)|(rng.random(len(X))<.1);logratio=-np.sum((z.conj()*d).real,axis=1)-norm**2/2;meet=small&(np.log(rng.random(len(X)))<np.minimum(0,logratio));e=d/np.maximum(norm,1e-300)[:,None];z2=z.copy();im=small&~meet;z2[im]-=2*np.sum((z[im].conj()*e[im]).real,axis=1)[:,None]*e[im]
    u2=C.a*Y+C.c*z2;u2[meet]=u1[meet]
    Xn,Yn=np.split(C.solve(np.concatenate([u1,u2])),2);Yn[meet]=Xn[meet];return Xn,Yn,u1,u2
def run(seed=202612270588,n=16,h=.008,r=-1.25,kt=1.6,mt=3.6):
    C=TrapChain(r,h);F=TrapChain(r,h/2);W=Rewards(C);rng=np.random.default_rng(seed);start=time.time();k=round(kt/h);m=round(mt/h)
    def noise():
        z1=realnoise(rng,n,C.N);z2=realnoise(rng,n,C.N);return z1,z2,(F.a*F.c*z1+F.c*z2)/C.c
    X=C.initial(rng,n);Y=C.initial(rng,n);XF=X.copy();YF=Y.copy();z1,z2,z=noise()
    X=C.solve(C.mean(X)+C.c*z);XF=F.solve(F.mean(XF)+F.c*z1);XF=F.solve(F.mean(XF)+F.c*z2)
    tau=np.zeros((2,n),int);base=np.zeros((2,n,20));corr=base.copy()
    for j in range(1,round((mt+10)/h)+1):
        for i,(u,v) in enumerate([(X,Y),(XF,YF)]):
            tau[i,(tau[i]==0)&np.all(u==v,axis=1)]=j
        if j>m and np.all(tau>0):break
        z1,z2,z=noise()
        Xn,Yn,U,V=step_trap(C,X,Y,z,rng)
        Xmid,Ymid,U1,V1=step_trap(F,XF,YF,z1,rng)
        XFn,YFn,U2,V2=step_trap(F,Xmid,Ymid,z2,rng)
        UF=F.a*U1+(U2-F.a*Xmid);VF=F.a*V1+(V2-F.a*Ymid)
        # Same reference lag, frozen eigen factors, weights, and orbit in both.
        assert np.max(abs(UF-(C.a*XF+C.c*z)))<1e-12
        for i,(u,v,un,vn,uu,vv) in enumerate([(X,Y,Xn,Yn,U,V),(XF,YF,XFn,YFn,UF,VF)]):
            if k<=j<=m:base[i]+=W.reward(u,un,uu)/(m-k+1)
            if j>k and not np.all(tau[i]>0):corr[i]+=min(1,(j-k)/(m-k+1))*(W.reward(u,un,uu)-W.reward(v,vn,vv))
        X,Y,XF,YF=Xn,Yn,XFn,YFn
        if j%round(1/h)==0:print(seed,j*h,np.count_nonzero(tau,axis=1).tolist(),time.time()-start,flush=True)
    assert np.all(tau>0) and j>m
    H=base+corr;D=H[1]-H[0];np.savez_compressed(here/f'trapezoid_ou_reward_repaired_{seed}.npz',H=H,base=base,corr=corr,tau=tau)
    out=dict(scope='paired invariant reward estimates for row-local fixed implicit numerical kernels; physical lag same, reference OU exact; continuum unresolved',seed=seed,n=n,h_coarse=h,h_fine=h/2,lag=h,r=r,tau=tau.tolist(),mean=H.mean(1).reshape(2,4,5).tolist(),SE=(H.std(1,ddof=1)/np.sqrt(n)).reshape(2,4,5).tolist(),delta=D.mean(0).reshape(4,5).tolist(),delta_SE=(D.std(0,ddof=1)/np.sqrt(n)).reshape(4,5).tolist(),elapsed=time.time()-start)
    (here/'trapezoid_ou_reward_levels_repaired.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
if __name__=='__main__':run()
