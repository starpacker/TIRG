"""Resummed exponential cubic Gaussian tangent control, bounded s cap.
Exact Gaussian product rule, lift by actual Euler camera-noise compensation.
"""
import numpy as np,sys,time,json
from pathlib import Path
from pilot_forward import realnoise,fields,modes,dot,vel,K,q,N,obs,nu
from ou_cubic_lift import split,scoregrad,U,adj
from second_poly import polynomial
here=Path(__file__).resolve().parent
nodes,weights=np.polynomial.legendre.leggauss(12);nodes=(nodes+1)/2;weights=weights/2
def clock_grad(seed,xi,dt):
 b=len(seed);n=len(xi);aa=np.exp(-q*dt);bb=np.sqrt(-np.expm1(-2*q*dt)/q)
 y=seed/np.sqrt(q);states=[];A=np.zeros(b)
 for j in range(n):
    v=U(y);states.append((y,v));A+=dt*dot(v,v);y=aa*y+bb*xi[j]
 lam=np.zeros_like(y);out=np.empty_like(xi)
 for j in range(n-1,-1,-1):
    y,v=states[j];out[j]=bb*lam;lam=aa*lam+2*dt*adj(y,v)
 return A,lam/np.sqrt(q),out
def run(seed,n=256,dt=.0005):
 rng=np.random.default_rng(seed);steps=round(.016/dt);frame=round(.004/dt);chunks=[];begin=time.time();capcount=0
 for i in range(0,n,32):
  b=min(32,n-i);seed0=realnoise(rng,b);xi=np.array([realnoise(rng,b)for j in range(steps)])
  S,v0,V=split(seed0,xi,dt);_,dg0,dg=scoregrad(seed0,xi,dt);R=dot(dg0,v0)+np.sum(dot(dg,V),axis=0)
  A,da0,da=clock_grad(seed0,xi,dt);RA=dot(da0,v0)+np.sum(dot(da,V),axis=0)
  # Clip only s, a>=0. Bounded derivative of exponential factor; include derivative of cap.
  Sc=np.clip(S,-2,2);der=(abs(S)<2).astype(float);capcount+=np.sum(der==0)
  ex=np.exp(Sc[:,None]*nodes[None,:]-A[:,None]*nodes[None,:]**2)
  g=ex@weights;gs=(ex@(weights*nodes))*der;ga=-(ex@(weights*nodes**2))
  ze=g*S-gs*R-ga*RA
  # compare raw model and explicit likelihood expansion diagnostic
  F=polynomial(seed0,xi,dt,False)
  X=seed0/np.sqrt(q);X[:,61]+=.824;h=v0/np.sqrt(q)
  Z=np.ones(b);corr=np.zeros(b)
  eta=realnoise(rng,b)[:,obs]
  for j in range(steps):
   XF=fields(X);KXF=fields(X*K);HF=fields(h);KHF=fields(h*K)
   B=-(1+K)*X+.02*(modes(XF*KXF)-.5*K*modes(XF*XF))-modes(XF**3)/6
   DB=-(1+K)*h+.02*(modes(HF*KXF+XF*KHF)-K*modes(XF*HF))-.5*modes(XF**2*HF)
   v=vel(X,'U-Plo-Slo');v*=np.minimum(1,5/np.maximum(np.linalg.norm(v,axis=1),1e-30))[:,None]
   theta=-np.sqrt(2*dt)*v;Z*=np.exp(dot(theta,xi[j])-.5*dot(theta,theta))
   X=X+dt*B+np.sqrt(2*dt)*xi[j];h=h+dt*DB+np.sqrt(2*dt)*V[j]
   if (j+1)%frame==0:
    eta=realnoise(rng,b)[:,obs];corr+=dot(-h[:,obs]/np.sqrt(nu),eta)
  lift=S+corr;lift2=.5*(S*S-R)+.5*S*corr;le=ze+g*corr
  chunks.append(np.column_stack([Z-1,Z-1-lift,Z-1-lift-lift2,Z-1-le,Z-1-S-F,R-2*A,RA,ze]))
 x=np.concatenate(chunks)
 out=dict(scope='bounded exponential product rule, Gaussian-initial nonlinear Euler development only',seed=seed,n=n,dt=dt,raw_MSE=float(np.mean(x[:,0]**2)),cubic_lift_MSE=float(np.mean(x[:,1]**2)),second_lift_MSE=float(np.mean(x[:,2]**2)),exponential_lift_MSE=float(np.mean(x[:,3]**2)),polynomial_approximation_MSE=float(np.mean(x[:,4]**2)),Stein_vs_clock_mismatch_MSE=float(np.mean(x[:,5]**2)),clock_directional_derivative_MSE=float(np.mean(x[:,6]**2)),mean_exponential_null=float(np.mean(x[:,7])),cap_hits=int(capcount),seconds=time.time()-begin)
 print(out,flush=True);return out
if __name__=='__main__':
 n=int(sys.argv[1])if len(sys.argv)>1 else 256
 out=[run(202612270312,n),run(202612270313,n)]
 (here/'exp_null.json').write_text(json.dumps(out,indent=2)+'\n')
