"""1D signed active Jacobian form variational search. Mathematical deterministic
Fourier fields only, no physical samples; not a uniform bound or proof."""
import numpy as np,json,math
from pathlib import Path
from scipy.linalg import solve
def basis(R):
 n=8*R+1;x=np.arange(n)/n*(2*math.pi);k=np.arange(1,R+1)
 c=np.cos(x[:,None]*k)*math.sqrt(2);s=np.sin(x[:,None]*k)*math.sqrt(2)
 B=np.c_[np.ones(n),c,s];D=np.c_[np.zeros(n),-s*k,c*k];D2=np.c_[np.zeros(n),-c*k*k,-s*k*k]
 return B,D,D2
def score(v,B,D,D2,R,reg,gradient=False):
 z=B@v;dz=D@v;w=z*z;n=len(z)
 G=B.T@(w[:,None]*B)/n;d=D2.T@w/n;e=(dz*dz).mean();scale=w.mean()
 G+=reg*scale*np.eye(G.shape[0]);a=solve(G,d,assume_a='pos',check_finite=False)
 phi=B@a;num=(D2@a*w).mean();den=R*np.sqrt((phi*phi*w).mean()*e)
 ratio=abs(num)/max(den,1e-28)
 if not gradient:return ratio,a
 q=float(d@a)
 dq=B.T@(4*z*(D2@a)-2*z*phi**2-2*reg*(a@a)*z)/n
 de=2*D.T@dz/n
 grad=dq/max(q,1e-30)-de/max(e,1e-30);grad-=v*(v@grad)
 return ratio,grad
rows=[]
for R in (3,4,8,12,16,24,32,48,64):
 B,D,D2=basis(R);best=None
 for seed in range(5):
  rng=np.random.default_rng(5501+100*R+seed);v=rng.normal(size=2*R+1)
  if seed==0:
   v[:]=0.;v[R]=1.
  if seed==1:
   x=np.arange(B.shape[0])/B.shape[0]*(2*math.pi);y=(1+np.cos(x))**R;v=B.T@y/B.shape[0]
  v/=np.linalg.norm(v);ma=np.zeros_like(v);vv=np.zeros_like(v)
  for t in range(200):
   a,g=score(v,B,D,D2,R,1e-8,True);g*=min(1,10/max(np.linalg.norm(g),1e-30));ma=.9*ma+.1*g;vv=.999*vv+.001*g*g
   v+=.02*(ma/(1-.9**(t+1)))/(np.sqrt(vv/(1-.999**(t+1)))+1e-8);v/=np.linalg.norm(v)
  vals=[]
  for reg in (1e-7,1e-9,1e-11,1e-13):
   a,ph=score(v,B,D,D2,R,reg);vals.append((float(a),reg,ph))
  a,reg,ph=max(vals,key=lambda x:x[0]);rec=dict(R=R,seed=seed,ratio=a,ridge=reg,z=v.tolist(),phi=(ph/np.linalg.norm(ph)).tolist())
  if best is None or a>best['ratio']:best=rec
 print(R,best['ratio'],flush=True);rows.append(best)
 Path('SIGNED_ACTIVE_FORM_1D_SEARCH.json').write_text(json.dumps(dict(scope='deterministic mathematical 1D variational lower bounds on signed active form constant, no physical samples, optimization not proof',rows=rows),indent=2)+'\n')
