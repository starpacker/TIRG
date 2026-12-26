"""Exact discrete conditional-increment Rao-Blackwell control for polynomial witness derivatives."""
from mass_tangent import *
def fg(X,H,cvar=None):
 # polynomial f,g for each feature, proper-complex noise conditional covariance.
 a=X[...,ca];u=H[...,ca];b=X[...,cb];v=H[...,cb]
 ar,ad,ac=a[...,0],a[...,1],a[...,2];ur,ud,uc=u[...,0],u[...,1],u[...,2]
 f=[ac];g=[ar*ad.conj()**2];df=[uc];dg=[ur*ad.conj()**2+2*ar*ad.conj()*ud.conj()]
 for i,j in [(0,1),(0,2),(1,2)]:
  fi=abs(a[...,i])**2+noise[i];gi=abs(a[...,j])**2+noise[j]
  if cvar is not None:fi=fi+cvar[ca[i]];gi=gi+cvar[ca[j]]
  f.append(fi);g.append(gi)
  df.append(2*(a[...,i].conj()*u[...,i]).real);dg.append(2*(a[...,j].conj()*u[...,j]).real)
 for i in range(3):
  j,l=[j for j in range(3)if j!=i]
  f.append(b[...,i]);g.append(b[...,j]*b[...,l]);df.append(v[...,i]);dg.append(v[...,j]*b[...,l]+b[...,j]*v[...,l])
 return np.stack([np.stack(t,axis=-1)for t in (f,g,df,dg)],axis=-2)
h=.004;wi=np.array([-.115,-.195,-.92]);ui=np.array([12,21,48]);ji=81-ui
cli=h*wi/((np.exp(-ui*h)-np.exp(-ji*h))/(ji-ui))
def merge(x):
 return np.concatenate([x[...,:4],(x[...,4:]*cli).sum(axis=-1)[...,None]],axis=-1)
def run2(seed,n=32,burn=6.,db=.012,dt=.0005):
 rng=np.random.default_rng(seed);t0=time.time()
 X=np.repeat((realnoise(rng,n)/np.sqrt(q))[None],3,axis=0);H=np.zeros_like(X)
 for j in range(round(burn/db)):
  X,H=step(X,H,realnoise(rng,n),db)
  if (j+1)%250==0:print('burn',seed,j+1,time.time()-t0,flush=True)
 start=X.copy();Z0=H.copy();rngstate=rng.bit_generator.state
 np.savez_compressed(here/f'init_{seed}.npz',X=start,H=Z0,rngstate=json.dumps(rngstate))
 a,b,c=kernels(dt)
 raw=np.zeros((3,n,7));dra=raw.copy();drift=raw.copy();dd=raw.copy()
 mart=raw.copy();dm=raw.copy()
 for edge0 in range(4):
  f0,g0,df0,dg0=np.moveaxis(fg(X,H),-2,0)
  for j in range(round(.004/dt)):
   D,DH=defect(X,H);m=a*X+b*D;Hn=a*H+b*DH
   cond=fg(m,Hn,c*c);prev=fg(X,H)
   X=m+c*realnoise(rng,n)[None];H=Hn
   actual=fg(X,H)
   z=cond-prev;w=actual-cond
   f,g,df,dg=np.moveaxis(z,-2,0);fn,gn,dfn,dgn=np.moveaxis(w,-2,0)
   drift+=(g0*f-f0*g).real/4;dd+=(dg0*f+g0*df-df0*g-f0*dg).real/4
   mart+=(g0*fn-f0*gn).real/4;dm+=(dg0*fn+g0*dfn-df0*gn-f0*dgn).real/4
  f,g,df,dg=np.moveaxis(actual,-2,0)
  raw+=(g0*f-f0*g).real/4;dra+=(dg0*f+g0*df-df0*g-f0*dg).real/4
 check=max(np.max(abs(raw-drift-mart)),np.max(abs(dra-dd-dm)))
 assert check<1e-10
 x=merge(raw);y=merge(drift);dx=merge(dra);dy=merge(dd)
 r0=estimators(dx);r1=estimators(dy)
 sd0=r0.std(axis=1,ddof=1);sd1=r1.std(axis=1,ddof=1)
 F0=estimators(x);F1=estimators(y)
 s0=F0.std(axis=1,ddof=1);s1=F1.std(axis=1,ddof=1)
 out=dict(scope='finite original-box numerical development; exact conditional Gaussian increment control of discretized witness and mass tangent, no stationary continuous price',seed=seed,n=n,burn=burn,burn_dt=db,movie_dt=dt,derivative_raw=summary(r0),derivative_martingale_removed=summary(r1),derivative_martingale_gain=(sd0**2/np.maximum(sd1**2,1e-300)).tolist(),total_derivative_gain=(sd0[0]**2/np.maximum(sd1**2,1e-300)).tolist(),value_raw=summary(F0),value_martingale_removed=summary(F1),value_martingale_gain=(s0**2/np.maximum(s1**2,1e-300)).tolist(),total_value_gain=(s0[0]**2/np.maximum(s1**2,1e-300)).tolist(),telescoping_max=float(check),seconds=time.time()-t0)
 np.savez_compressed(here/f'init_{seed}.npz',X=start,H=Z0,rngstate=json.dumps(rngstate))
 print(json.dumps(out),flush=True);return out
if __name__=='__main__':
 out=[]
 for s,db,dt in [(202612270408,.012,.001),(202612270409,.006,.0005)]:
  out.append(run2(s,32,6.,db,dt));(here/'martingale_tangent.json').write_text(json.dumps(out,indent=2)+'\n')
