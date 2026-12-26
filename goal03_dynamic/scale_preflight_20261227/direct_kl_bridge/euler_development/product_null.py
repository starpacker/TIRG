"""Deterministic second-order null from Gaussian divergence product rule.
For S=δ(v0), δ(S v0)=S²−DS·v0; lifted camera compensation scales by S.
"""
import sys,time,json
from pathlib import Path
import numpy as np
from pilot_forward import realnoise,fields,modes,dot,vel,K,q,N,obs,nu
from ou_cubic_lift import split,scoregrad
from second_poly import polynomial
here=Path(__file__).resolve().parent
def run(seed,n=256,dt=.0005):
 rng=np.random.default_rng(seed);steps=round(.016/dt);frame=round(.004/dt);chunks=[];begin=time.time()
 for i in range(0,n,32):
  b=min(32,n-i);seed0=realnoise(rng,b);xi=np.array([realnoise(rng,b)for j in range(steps)])
  S,v0,V=split(seed0,xi,dt)
  f0,grad0,grad=scoregrad(seed0,xi,dt)
  assert np.max(abs(S-f0))<1e-11
  R=dot(grad0,v0)+np.sum(dot(grad,V),axis=0)
  z2=.5*(S*S-R)
  F=polynomial(seed0,xi,dt,False)
  X=seed0/np.sqrt(q);X[:,61]+=.824;h=v0/np.sqrt(q)
  Z=np.ones(b);noise_correction=np.zeros(b);price=np.zeros(b)
  eta=realnoise(rng,b)[:,obs]
  for j in range(steps):
   XF=fields(X);KXF=fields(X*K);HF=fields(h);KHF=fields(h*K)
   B=-(1+K)*X+.02*(modes(XF*KXF)-.5*K*modes(XF*XF))-modes(XF**3)/6
   DB=-(1+K)*h+.02*(modes(HF*KXF+XF*KHF)-K*modes(XF*HF))-.5*modes(XF**2*HF)
   v=vel(X,'U-Plo-Slo');v*=np.minimum(1,5/np.maximum(np.linalg.norm(v,axis=1),1e-30))[:,None]
   theta=-np.sqrt(2*dt)*v;Z*=np.exp(dot(theta,xi[j])-.5*dot(theta,theta))
   X=X+dt*B+np.sqrt(2*dt)*xi[j];h=h+dt*DB+np.sqrt(2*dt)*V[j]
   if (j+1)%frame==0:
    eta=realnoise(rng,b)[:,obs]
    noise_correction+=dot(-h[:,obs]/np.sqrt(nu),eta)
    price+=np.sum(abs(h[:,obs])**2/nu,axis=-1)
  lift=S+noise_correction;lift2=z2+.5*S*noise_correction
  chunks.append(np.column_stack([Z-1,Z-1-lift,Z-1-lift-lift2,Z-1-S-F,F-z2,price, S,z2,R]))
 x=np.concatenate(chunks)
 out=dict(scope='Gaussian start numerical Euler, lifted true discrete polynomial null, no physical bound',seed=seed,n=n,dt=dt,raw_MSE=float(np.mean(x[:,0]**2)),cubic_lifted_MSE=float(np.mean(x[:,1]**2)),second_product_lift_MSE=float(np.mean(x[:,2]**2)),polynomial_approximation_error_MSE=float(np.mean(x[:,3]**2)),remaining_polynomial_MSE=float(np.mean(x[:,4]**2)),mean_second_null=float(np.mean(x[:,7])),mean_R=float(np.mean(x[:,8])),mean_S_sq=float(np.mean(x[:,6]**2)),seconds=time.time()-begin)
 print(out,flush=True);return out
if __name__=='__main__':
 n=int(sys.argv[1])if len(sys.argv)>1 else 256
 out=[run(202612270312,n),run(202612270313,n)]
 (here/'product_null.json').write_text(json.dumps(out,indent=2)+'\n')
