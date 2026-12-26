"""Replay stored Gaussian-past movie; stationary OU-generator control on exact discrete increments."""
from martingale_tangent import *
alpha=np.array([q[ca[2]],2*q[ca[0]],2*q[ca[0]],2*q[ca[1]],*q[cb]])
beta=np.array([q[ca[0]]+2*q[ca[1]],2*q[ca[1]],2*q[ca[2]],2*q[ca[2]],sum(q[cb])-q[cb[0]],sum(q[cb])-q[cb[1]],sum(q[cb])-q[cb[2]]])
cpsi=(np.exp(-alpha*h)-np.exp(-beta*h))/(1-np.exp(-(alpha+beta)*h))
def centered(X,H,cvar=None):
 z=fg(X,H,cvar).copy()
 z[...,0,1:4]-=np.array([1/q[ca[0]]+noise[0],1/q[ca[0]]+noise[0],1/q[ca[1]]+noise[1]])
 z[...,1,1:4]-=np.array([1/q[ca[1]]+noise[1],1/q[ca[2]]+noise[2],1/q[ca[2]]+noise[2]])
 return z
def ctrl(z):
 f,g,df,dg=np.moveaxis(z,-2,0)
 return cpsi*(f*g).real,cpsi*(df*g+f*dg).real
def replay(seed,dt):
 data=np.load(here/f'init_{seed}.npz');X=data['X'].copy();H=data['H'].copy();n=X.shape[1]
 rng=np.random.default_rng();rng.bit_generator.state=json.loads(str(data['rngstate']))
 a,b,c=kernels(dt);shape=(3,n,7)
 F0=np.zeros(shape);F1=F0.copy();F2=F0.copy();d0=F0.copy();d1=F0.copy();d2=F0.copy()
 for edge0 in range(4):
  f0,g0,df0,dg0=np.moveaxis(centered(X,H),-2,0)
  rr0,gg0,rrd,ggd=np.moveaxis(fg(X,H),-2,0)
  for j in range(round(h/dt)):
   D,DH=defect(X,H);m=a*X+b*D;Hn=a*H+b*DH
   z=fg(m,Hn,c*c)-fg(X,H)
   before=centered(X,H);after=centered(m,Hn,c*c)
   w=after-before
   f,g,df,dg=np.moveaxis(z,-2,0)
   F0+=(gg0*f-rr0*g).real/4;d0+=(ggd*f+gg0*df-rrd*g-rr0*dg).real/4
   f,g,df,dg=np.moveaxis(w,-2,0)
   F1+=(g0*f-f0*g).real/4;d1+=(dg0*f+g0*df-df0*g-f0*dg).real/4
   p0,pd0=ctrl(before);p1,pd1=ctrl(after)
   F2+=((g0*f-f0*g).real+p1-p0)/4
   d2+=((dg0*f+g0*df-df0*g-f0*dg).real+pd1-pd0)/4
   X=m+c*realnoise(rng,n)[None];H=Hn
 estim=[estimators(merge(x))for x in (F0,F1,F2)];deriv=[estimators(merge(x))for x in (d0,d1,d2)]
 def result(z):
  sd=[x.std(axis=1,ddof=1)for x in z]
  return dict(stages=[summary(x)for x in z],gain_vs_uncentered=[(sd[0]**2/np.maximum(s*s,1e-300)).tolist()for s in sd])
 out=dict(scope='same exact dev film seeds, centered pairs and stationary OU-generator zero mean control using exact conditional increments, finite-burn/timestep bias not certified',seed=seed,n=n,movie_dt=dt,stage_names=['martingale','centered','centered_plus_OU_control'],coefficients=cpsi.tolist(),value=result(estim),derivative=result(deriv))
 print(json.dumps(out),flush=True);return out
if __name__=='__main__':
 out=[]
 for s,dt in [(202612270408,.001),(202612270409,.0005)]:
  while not (here/f'init_{s}.npz').exists():time.sleep(1)
  out.append(replay(s,dt));(here/'stationary_control.json').write_text(json.dumps(out,indent=2)+'\n')
