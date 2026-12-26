"""Original R3 physical active ±g sign copies, reversible passive reference MH
with same innovations; OU-orbit reward pilot, no actual continuum or KL certificate."""
from reversible_trapezoid_reference import *
from orbit_ou_reward import Rewards
def step(C,X,Y,z,rng):
    mx=C.mean(X);u1=mx+C.c*z;U=C.a*X+C.c*z
    if np.all(X==Y):
        Xn=C.half(C.solve(u1));return Xn,Xn.copy(),U,U.copy()
    my=C.mean(Y);d=(mx-my)/C.c;norm=np.linalg.norm(d,axis=1);small=(norm<2.5)|(rng.random(len(X))<.1)
    meet=small&(np.log(rng.random(len(X)))<np.minimum(0,-np.sum((z.conj()*d).real,axis=1)-norm**2/2));e=d/np.maximum(norm,1e-300)[:,None]
    z2=z.copy();im=small&~meet;z2[im]-=2*np.sum((z[im].conj()*e[im]).real,axis=1)[:,None]*e[im];z2[meet]=z[meet]+d[meet]
    u2=my+C.c*z2;u2[meet]=u1[meet];V=C.a*Y+C.c*z2
    Xn,Yn=np.split(C.half(C.solve(np.concatenate([u1,u2]))),2);Yn[meet]=Xn[meet]
    return Xn,Yn,U,V
def run(seed=202612270603,R=3,r=1.,h=.004,n=16,kt=1.2,mt=3.6,H=2.1):
    C=StrangChain(R,r,h);N=StrangChain(R,r,h);N.model.g=-N.model.g;N.model.b=-N.model.b
    refs=[PassiveTrapReference(R,r,h,H),PassiveTrapReference(R,r,h,-H)]
    W=Rewards(C);rng=np.random.default_rng(seed);start=time.time();k=round(kt/h);m=round(mt/h)
    rx=[Q.sample(rng,n)for Q in refs];cache=[Q.props(v)for Q,v in zip(refs,rx)]
    print('refs sampled', [Q.rejection_proposals for Q in refs], time.time()-start,flush=True)
    def init():
        Z=realnoise(rng,n,C.N)/np.sqrt(C.q);Xp=Z.copy();Xm=Z.copy();Xp[:,C.model.i0]+=C.model.b[0];Xm[:,C.model.i0]+=N.model.b[0];return [Xp,Xm]
    X=init();Y=init();z=realnoise(rng,n,C.N);X=[P.half(P.solve(P.mean(x)+P.c*z))for P,x in zip([C,N],X)]
    tau=np.zeros((2,n),int);base=np.zeros((2,n,20));corr=base.copy();ref=base.copy()
    for j in range(1,round((mt+10)/h)+1):
        for i,(x,y) in enumerate(zip(X,Y)):tau[i,(tau[i]==0)&np.all(x==y,axis=1)]=j
        if j>m and np.all(tau>0):break
        z=realnoise(rng,n,C.N)
        for i,P in enumerate([C,N]):
            Xn,Yn,U,V=step(P,X[i],Y[i],z,rng)
            rnext,cnext,rproposal,rU,prob=refs[i].step(rx[i],z,rng,cache[i])
            if k<=j<=m:
                base[i]+=W.reward(X[i],Xn,U)/(m-k+1)
                # Rao-Blackwell over reversible MH acceptance conditional on its proposal.
                ref[i]+=(prob[:,None]*W.reward(rx[i],rproposal,rU)+(1-prob[:,None])*W.reward(rx[i],rx[i],rU))/(m-k+1)
            if j>k and not np.all(tau[i]>0):corr[i]+=min(1,(j-k)/(m-k+1))*(W.reward(X[i],Xn,U)-W.reward(Y[i],Yn,V))
            X[i],Y[i]=Xn,Yn;rx[i],cache[i]=rnext,cnext
        if j%round(1/h)==0:print(seed,j*h,np.count_nonzero(tau,axis=1).tolist(),[Q.accepted/Q.proposed for Q in refs],time.time()-start,flush=True)
    assert np.all(tau>0) and j>m
    A=base+corr;par=np.tile(np.array([1,1,1,1,-1]),4);signmix=(A[0]+A[1]*par)/2;refmix=(ref[0]+ref[1]*par)/2;cv=signmix-refmix;B=np.stack([A[0],signmix,cv]);se=B.std(1,ddof=1)/np.sqrt(n)
    out=dict(scope='fixed numerical physical R3 active sign antithetic and reversible tilted reference (auxiliary only), ideal root/MH identity numerically approximated, no continuum or KL',seed=seed,R=R,h=h,n=n,tau=tau.tolist(),ref_H=H,ref_acceptance=[Q.accepted/Q.proposed for Q in refs],ref_proposals=[Q.rejection_proposals for Q in refs],estimators=['active_plus','sign_even_A_odd_B','minus_RaoBlackwell_reversible_ref'],order=['raw_fixed','raw_orbit','OU_fixed','OU_orbit'],mean=B.mean(1).reshape(3,4,5).tolist(),SE=se.reshape(3,4,5).tolist(),variance_gain=(se[0][None,:]/se).reshape(3,4,5).__pow__(2).tolist(),ref_mean=refmix.mean(0).reshape(4,5).tolist(),elapsed=time.time()-start)
    np.savez_compressed(here/f'antithetic_reference_{seed}.npz',A=A,ref=ref,B=B,corr=corr,tau=tau)
    (here/'antithetic_reversible_reward.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
if __name__=='__main__':run()
