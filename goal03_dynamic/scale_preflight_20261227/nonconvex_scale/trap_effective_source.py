"""Fresh stationary fixed-kernel zero-mode effective-source decomposition with block-lag correction."""
from trapezoid_kernel import *
def run(seed=202612270594,n=24,h=.004,lag=.016,kt=1.6,mt=4.0):
 C=TrapChain(h=h);rng=np.random.default_rng(seed);start=time.time();k=round(kt/lag);m=round(mt/lag);steps=round(lag/h);centers=np.array([0,.5,1,1.5,2,2.5]);width=.35
 def obs(X):
  z=X[:,C.model.i0].real;V=np.sum(abs(X)**2,axis=1);q2=V-z*z;G=np.sum(C.model.K*abs(X)**2,axis=1);q=C.model.field(X)-z[:,None,None,None];q3=np.mean(q**3,axis=(-3,-2,-1))
  a=C.model.g*G;c=-C.model.u*q3/6;s=a+c;rest=-C.r*z-C.model.u*z**3/6-C.model.u*z*q2/2;B=s+rest
  chi=np.exp(-.5*((z[:,None]-centers)/width)**2);dchi=-(z[:,None]-centers)*chi/width**2
  loc=np.stack([chi,chi*s[:,None],chi*a[:,None],chi*c[:,None],chi*B[:,None],dchi],axis=-1)
  return np.c_[z,q2,q3,a,c,s,rest,B,loc.reshape(len(X),-1)]
 X=C.initial(rng,n);Y=C.initial(rng,n)
 for _ in range(steps):X=C.prop(X,rng)
 base=np.zeros_like(obs(X));corr=base.copy();tau=np.zeros(n,int)
 for j in range(1,round((mt+12)/lag)+1):
  tau[(tau==0)&np.all(X==Y,axis=1)]=j
  if k<=j<=m:base+=obs(X)/(m-k+1)
  if j>k and not np.all(tau>0):corr+=min(1,(j-k)/(m-k+1))*(obs(X)-obs(Y))
  if j>=m and np.all(tau>0):break
  for _ in range(steps):X,Y,_,_=step_trap(C,X,Y,realnoise(rng,n,C.N),rng)
  if j%round(1/lag)==0:print(seed,j*lag,np.count_nonzero(tau),time.time()-start,flush=True)
 assert np.all(tau>0) and j>=m
 H=base+corr;mu=H.mean(0);L=mu[8:].reshape(len(centers),6);loc=H[:,8:].reshape(n,len(centers),6)
 assert np.all(L[:,0]>0)
 vals=L[:,1:4]/L[:,:1];ratio_se=np.std((loc[:,:,1:4]-vals[None]*loc[:,:,:1])/L[None,:,:1],axis=0,ddof=1)/np.sqrt(n)
 out=dict(scope='stationary fixed second-order numerical kernel; localized effective source and actual continuous generator null diagnostic; not priced continuum, conditional ratio nonlinear',seed=seed,n=n,h=h,lag=lag,centers=centers.tolist(),width=width,mean=mu[:8].tolist(),SE=(H.std(0,ddof=1)/np.sqrt(n))[:8].tolist(),localized_weight=L[:,0].tolist(),localized_source_active_skew=vals.tolist(),localized_ratio_SE=ratio_se.tolist(),generator_null=(L[:,4]+L[:,5]).tolist(),generator_null_SE=((loc[:,:,4]+loc[:,:,5]).std(0,ddof=1)/np.sqrt(n)).tolist(),tau=tau.tolist(),elapsed=time.time()-start)
 np.savez_compressed(here/f'trap_effective_source_{seed}.npz',H=H,base=base,corr=corr,tau=tau)
 (here/'trap_effective_source.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
if __name__=='__main__':run()
