"""Original 123-mode physical plus/minus/zero common pullback, coupled h/burn levels.
Frozen whole-movie A; passive numerical witness removed only in continuum telescope."""
from frozen_movie_control import *
class PullChain(Chain):
    def __init__(self,h,g=.02):
        self.model=Model(3,[1.],1);self.model.m[0]=2.974;self.model.g=g;self.q=self.model.K+2.974;self.h=h;self.r=1.
        self.a=np.exp(-self.q*h);self.beta=-np.expm1(-self.q*h)/self.q;self.c=np.sqrt(-np.expm1(-2*self.q*h)/self.q)
        self.A=self.a/self.beta;self.N=len(self.q);self.L=-1.;self.alpha=self.A.min()+1;self.it=0;self.maxres=0.
def run(seed=202612270605,n=12,h=.004,extra=.8,burn=3.2,sample=1.2):
    C=PullChain(h,.02);F=PullChain(h/2,.02);CP=PullChain(h,0.);FP=PullChain(h/2,0.)
    W=FrozenMovie(C,h);rng=np.random.default_rng(seed);start=time.time()
    # plus physical and plus with opposite Brownian are both solved by same drift; second is minus physical under global inversion.
    Z0=realnoise(rng,n,C.N)/np.sqrt(C.q);A=np.r_[Z0,-Z0];P=Z0.copy();AF=A.copy();PF=P.copy()
    def advance(C,CP,A,P,z):
        uz=C.c*z;An=C.solve(C.a*A+np.r_[uz,-uz]);Pn=CP.solve(CP.a*P+uz)
        return An,Pn
    for j in range(round(extra/(h/2))):
        z=realnoise(rng,n,C.N);AF,PF=advance(F,FP,AF,PF,z)
    print('extra burn done',time.time()-start,flush=True)
    # Coarse start uses same initial random draw independent of all overlap increments.
    frames=[[],[]];increments=[[],[]]
    steps=round((burn+sample)/h);k=round(burn/h)
    for j in range(steps+1):
        if j>=k:
            frames[0].append(np.stack([A[:n],-A[n:],P]));frames[1].append(np.stack([AF[:n],-AF[n:],PF]))
        if j==steps:break
        z1=realnoise(rng,n,C.N);z2=realnoise(rng,n,C.N);z=(F.a*F.c*z1+F.c*z2)/C.c;u=C.c*z
        if j>=k:
            # original plus, physical negative after inversion, and passive share same OU increment.
            increments[0].append(u);increments[1].append(F.a*F.c*z1+F.c*z2)
        A,P=advance(C,CP,A,P,z);AF,PF=advance(F,FP,AF,PF,z1);AF,PF=advance(F,FP,AF,PF,z2)
        if (j+1)%round(1/h)==0:print(seed,(j+1)*h,time.time()-start,flush=True)
    out=[]
    for l in range(2):
        H=np.zeros((n,5));N=len(frames[l])-4
        for j in range(N):
            film=np.stack(frames[l][j:j+5]) # (5,sign,n,Nmode)
            U=[film[0]]
            for z in increments[l][j:j+4]:U.append(C.a*U[-1]+z[None])
            ctrl=np.array([W.control(film[:,s],np.array(U)[:,s])for s in range(3)])
            # raw fixed plus, raw orbit plus, OU orbit plus, sign+passive antithetic raw orbit, sign+passive antithetic controlled orbit
            H+=np.c_[ctrl[0,:,0],ctrl[0,:,1],ctrl[0,:,3],(ctrl[0,:,1]+ctrl[1,:,1])/2-ctrl[2,:,1],(ctrl[0,:,3]+ctrl[1,:,3])/2-ctrl[2,:,3]]/N
        out.append(H)
    H=np.stack(out);D=H[1]-H[0];se=H.std(1,ddof=1)/np.sqrt(n);de=D.std(0,ddof=1)/np.sqrt(n)
    data=dict(scope='original physical R3 antithetic common pullback coupled burn/step pilot; fixed numerical finite-burn, only continuum telescoping limit unbiased; no confidence or KL',seed=seed,n=n,h_coarse=h,h_fine=h/2,burn_coarse=burn,burn_fine=burn+extra,frame=h,sample=sample,columns=['plus_raw_fixed','plus_raw_orbit','plus_OU_orbit','even_minus_passive_raw_orbit','even_minus_passive_OU_orbit'],mean=H.mean(1).tolist(),SE=se.tolist(),variance_gain=((se[:,0,None]/se)**2).tolist(),delta=D.mean(0).tolist(),delta_SE=de.tolist(),delta_gain=((de[0]/de)**2).tolist(),elapsed=time.time()-start)
    np.savez_compressed(here/f'antithetic_pullback_{seed}.npz',H=H);(here/'antithetic_pullback_levels.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data),flush=True)
if __name__=='__main__':run()
