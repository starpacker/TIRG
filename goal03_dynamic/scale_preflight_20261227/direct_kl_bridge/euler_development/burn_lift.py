"""Six-time-unit finite Gaussian past exponential-Euler development burn.
Exact OU standardized seed pullback lifts hidden null through nonlinear past.
Not exact stationary law or continuum; no acceptance.
"""
import sys,json,time
from pathlib import Path
import numpy as np
from pilot_forward import realnoise,fields,modes,dot,vel,K,q,N,obs,nu
from ou_cubic_lift import split,scoregrad
here=Path(__file__).resolve().parent
def drift(X):
 XF=fields(X);KXF=fields(X*K)
 B=-(1+K)*X+.02*(modes(XF*KXF)-.5*K*modes(XF*XF))-modes(XF**3)/6
 return B,XF,KXF
def jac(h,XF,KXF):
 HF=fields(h);KHF=fields(h*K)
 return -(1+K)*h+.02*(modes(HF*KXF+XF*KHF)-K*modes(XF*HF))-.5*modes(XF**2*HF)
def run(seed,n=32,dtburn=.01,burn=6.,dt=.0005):
 rng=np.random.default_rng(seed);M=round(burn/dtburn);steps=round(.016/dt);frame=round(.004/dt)
 a=np.exp(-q*dtburn);bb=-np.expm1(-q*dtburn)/q;cc=np.sqrt(-np.expm1(-2*q*dtburn)/q)
 xinit=realnoise(rng,n);X=xinit/np.sqrt(q);X[:,61]+=.824;Y=xinit/np.sqrt(q)
 past=[];begin=time.time()
 for j in range(M):
  past.append(X.copy());B,_,_=drift(X);y=X.copy();y[:,61]-=.824;D=B+q*y
  z=realnoise(rng,n);y=a*y+bb*D+cc*z;X=y.copy();X[:,61]+=.824
  Y=a*Y+cc*z
  assert np.max(np.linalg.norm(X,axis=1))<10
 print(seed,'burn complete',M,'sec',time.time()-begin,flush=True)
 startX=X.copy();seed0=Y*np.sqrt(q);xi=np.array([realnoise(rng,n)for _ in range(steps)])
 S,v0,V=split(seed0,xi,dt);_,g0,g=scoregrad(seed0,xi,dt);R=dot(g0,v0)+np.sum(dot(g,V),axis=0)
 z2=.5*(S*S-R);factor=1+.5*S
 # pull back entire cubic+product Gaussian vector via exact linear OU source map
 v0=v0*factor[:,None];V=V*factor[None,:,None]
 h=a**M*v0/np.sqrt(q)
 for j in range(M):
  B,XF,KXF=drift(past[j]);D=jac(h,XF,KXF)+q*h
  dx=cc*np.sqrt(q)*a**(M-1-j)*v0
  h=a*h+bb*D+cc*dx
 print(seed,'past tangent complete, max |h|',np.max(np.linalg.norm(h,axis=1)),flush=True)
 Z=np.ones(n);zc=S+z2;cost=np.zeros(n);eta=realnoise(rng,n)[:,obs]
 zc+=dot(-h[:,obs]/np.sqrt(nu),eta);cost+=np.sum(abs(h[:,obs])**2/nu,axis=1)
 for j in range(steps):
  B,XF,KXF=drift(X);DB=jac(h,XF,KXF)
  v=vel(X,'U-Plo-Slo');v*=np.minimum(1,5/np.maximum(np.linalg.norm(v,axis=1),1e-30))[:,None]
  theta=-np.sqrt(2*dt)*v;Z*=np.exp(dot(theta,xi[j])-.5*dot(theta,theta))
  X=X+dt*B+np.sqrt(2*dt)*xi[j];h=h+dt*DB+np.sqrt(2*dt)*V[j]
  if (j+1)%frame==0:
   eta=realnoise(rng,n)[:,obs];zc+=dot(-h[:,obs]/np.sqrt(nu),eta);cost+=np.sum(abs(h[:,obs])**2/nu,axis=1)
 raw=Z-1;res=raw-zc
 out=dict(scope='finite nonlinear Gaussian-past exponential Euler burn, low Hodge reverse, same OU standardized hidden polynomial pulled back to Gaussian innovations; approximate stationary diagnostic only',seed=seed,n=n,burn=burn,dtburn=dtburn,movie_dt=dt,initial_zero_mode_mean=float(startX[:,61].real.mean()),initial_nonzero_power_mean=float(np.mean(np.sum(abs(startX[:,np.arange(123)!=61])**2,axis=1))),initial_difference_from_OU_rms=float(np.sqrt(np.mean(np.sum(abs(startX-Y-np.eye(123)[61]*.824)**2,axis=1)))),raw_MSE=float(np.mean(raw**2)),pulled_back_product_lift_MSE=float(np.mean(res**2)),camera_compensation_variance=float(np.mean(cost)),mean_null=float(np.mean(zc)),seconds=time.time()-begin)
 print(out,flush=True);return out
if __name__=='__main__':
 n=int(sys.argv[1])if len(sys.argv)>1 else 32
 out=[run(202612270341,n,.01),run(202612270342,n,.005)]
 (here/'burn_lift.json').write_text(json.dumps(out,indent=2)+'\n')
