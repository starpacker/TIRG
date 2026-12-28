"""Deterministic 2D/3D Fourier-ball signed form optimization, not an upper bound.
Mathematical fields only; no physical trajectory or observation."""
import numpy as np,json,math
from itertools import product
from scipy.fft import fftn,ifftn,next_fast_len
from scipy.linalg import solve
from pathlib import Path
class Box:
 def __init__(self,R,d):
  W=np.array([p for p in product(range(-R,R+1),repeat=d)if sum(x*x for x in p)<=R*R])
  self.W=W;self.K=(W*W).sum(1);self.n=len(W);self.G=next_fast_len(4*R+1);self.shape=(self.G,)*d;self.sz=self.G**d;self.R=R;self.d=d
  self.ids=tuple((W%self.G).T);a=(W[:,None,:]-W[None,:,:])%self.G;self.diff=tuple(a.transpose(2,0,1))
 def field(self,v):
  a=np.zeros(self.shape,complex);a[self.ids]=v
  return (ifftn(a)*self.sz).real
 def modes(self,z):return (fftn(z)/self.sz)[self.ids]
 def score(self,v,reg,grad=False):
  z=self.field(v);w=z*z;wk=fftn(w)/self.sz;G=wk[self.diff].copy();d=-self.K*wk[self.ids];e=(self.K*abs(v)**2).sum();scale=w.mean()
  G+=reg*scale*np.eye(self.n);a=solve(G,d,assume_a='pos',check_finite=False)
  phi=self.field(a);dphi=self.field(-self.K*a);num=(dphi*w).mean();den=self.R*np.sqrt((phi*phi*w).mean()*e);ratio=abs(num)/max(den,1e-28)
  if not grad:return ratio,a
  q=float(np.vdot(d,a).real);dq=self.modes(4*z*dphi-2*z*phi**2-2*reg*np.vdot(a,a).real*z);de=2*self.K*v
  ge=dq/max(q,1e-30)-de/max(e,1e-30);ge-=v*np.vdot(v,ge).real
  return ratio,ge
rows=[]
for d,R in [(2,1),(2,2),(2,3),(2,4),(2,6),(3,1),(3,2),(3,3),(3,4)]:
 A=Box(R,d);best=None
 for seed in range(4 if R<=3 else 3):
  rng=np.random.default_rng(5133+100*R+10*d+seed)
  if seed==0:
   x=np.zeros(A.n,complex);p=(R,)+(0,)*(d-1);i=np.where((A.W==p).all(1))[0][0];j=np.where((A.W==-np.array(p)).all(1))[0][0];iz=np.where((A.W==0).all(1))[0][0];x[i]=x[j]=.5;x[iz]=math.sqrt(.78989794856);v=x
  else:v=rng.normal(size=A.n)+1j*rng.normal(size=A.n);v=.5*(v+v[::-1].conj())
  v/=np.linalg.norm(v);ma=np.zeros_like(v);vv=np.zeros(A.n)
  for t in range(120 if R<=3 else 75):
   _,g=A.score(v,1e-8,True);g*=min(1,10/max(np.linalg.norm(g),1e-30));ma=.9*ma+.1*g;vv=.999*vv+.001*abs(g)**2
   v+=.02*(ma/(1-.9**(t+1)))/(np.sqrt(vv/(1-.999**(t+1)))+1e-8);v=.5*(v+v[::-1].conj());v/=np.linalg.norm(v)
  vals=[]
  for reg in (1e-7,1e-9,1e-11,1e-13):
   rat,ph=A.score(v,reg);vals.append((float(rat),reg,ph))
  rat,reg,ph=max(vals,key=lambda x:x[0]);row=dict(dimension=d,R=R,mode_count=A.n,seed=seed,ratio=rat,ridge=reg,z_real=v.real.tolist(),z_imag=v.imag.tolist(),phi_real=(ph/np.linalg.norm(ph)).real.tolist(),phi_imag=(ph/np.linalg.norm(ph)).imag.tolist())
  if best is None or rat>best['ratio']:best=row
 print(d,R,best['ratio'],flush=True);rows.append(best)
 Path('SIGNED_ACTIVE_FORM_BALL_SEARCH.json').write_text(json.dumps(dict(scope='mathematical 2D/3D Fourier-ball variational lower bounds; no physical samples or uniform proof',rows=rows),indent=2)+'\n')
