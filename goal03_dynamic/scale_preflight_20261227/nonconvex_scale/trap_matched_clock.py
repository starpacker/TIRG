"""Fresh independent second-order fixed-step static and shell clock calibration;
lag-corrected stationary estimates. No continuum constant or certification."""
from trapezoid_kernel import *
def run(seed=202612270590,n=20,h=.004,kt=1.6,mt=3.6):
 C=TrapChain(h=h);rng=np.random.default_rng(seed);start=time.time();k=round(kt/h);m=round(mt/h);lags=np.arange(0,.201,.008);jj=np.rint(lags/h).astype(int);win=jj[-1]+1
 X0=C.initial(rng,n);Y=C.initial(rng,n);X=C.prop(X0,rng);Xs=[X0.copy(),X.copy()];Ys=[Y.copy()];tau=np.zeros(n,int)
 for j in range(1,round((mt+10)/h)+1):
  tau[(tau==0)&np.all(X==Y,axis=1)]=j
  if np.all(tau>0) and j>=max(m,int(tau.max()))+win:break
  X,Y,_,_=step_trap(C,X,Y,realnoise(rng,n,C.N),rng);Xs.append(X.copy());Ys.append(Y.copy())
  if j%round(1/h)==0:print(seed,j*h,np.count_nonzero(tau),time.time()-start,flush=True)
 assert np.all(tau>0) and j>=max(m,int(tau.max()))+win
 Xs=np.array(Xs);Ys=np.array(Ys);i0=C.model.i0;sh=C.model.K==9;b=C.model.b[0]
 def f(A):
  z=A[0,:,i0].real-b;return np.column_stack([z,z*z,*[np.mean((A[0][:,sh].conj()*A[t][:,sh]).real,axis=1) for t in jj]])
 base=np.zeros((n,2+len(jj)));corr=base.copy()
 for j in range(k,max(m+1,int(tau.max()))):
  if j<=m:base+=f(Xs[j:j+win])/(m-k+1)
  if j>k and j<int(tau.max()):corr+=min(1,(j-k)/(m-k+1))*(f(Xs[j:j+win])-f(Ys[j-1:j-1+win]))
 H=base+corr;mu=H.mean(0);S0=mu[1]-((H[:,0].sum())**2-(H[:,0]**2).sum())/(n*(n-1));rat=S0/mu[2];acf=mu[2:]/mu[2];ix=np.flatnonzero(acf<np.exp(-1));clock=None if not len(ix) else float(np.interp(np.exp(-1),acf[ix[0]-1:ix[0]+1][::-1],lags[ix[0]-1:ix[0]+1][::-1]))
 np.savez_compressed(here/f'trap_clock_{seed}.npz',H=H,base=base,corr=corr,tau=tau)
 out=dict(scope='stationary fixed numerical kernel of second-order method (unpriced continuum constant); independent clock and static calibration',seed=seed,n=n,h=h,lags=lags.tolist(),mean=mu.tolist(),SE=(H.std(0,ddof=1)/np.sqrt(n)).tolist(),S0=float(S0),ratio=float(rat),xi_over_L=float(np.sqrt(max(0,rat-1))/(2*np.pi)),acf=acf.tolist(),clock=clock,tau=tau.tolist(),elapsed=time.time()-start)
 (here/'trap_matched_clock.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
if __name__=='__main__':run()
