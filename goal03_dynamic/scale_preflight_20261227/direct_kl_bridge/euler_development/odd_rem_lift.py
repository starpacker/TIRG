"""Deterministic endpoint cancellation of odd remaining polynomial by lifted rotation.
Auxiliary Gaussian rotates hidden source from x_H to minus x_H, no random endpoint noise.
"""
import sys,time,json
from pathlib import Path
import numpy as np
from pilot_forward import realnoise,fields,modes,dot,vel,K,q,N,obs,hidden,nu
from ou_cubic_lift import split,scoregrad
from rem_parity import rem
from rem_grad import value_gradient
here=Path(__file__).resolve().parent
nodes,weights=np.polynomial.legendre.leggauss(16);nodes=(nodes+1)*np.pi/2;weights=weights*np.pi/2
def control(seed,xi,dt,rng):
 px=seed.copy();px[:,hidden]=0;pz=xi.copy();pz[:,:,hidden]=0
 sh=seed-px;xh=xi-pz;eta=realnoise(rng,len(seed));eta[:,obs]=0
 probe=np.array([realnoise(rng,len(seed))for _ in range(len(xi))]);probe[:,:,obs]=0
 f=rem(seed,xi,dt);fneg=rem(px-sh,pz-xh,dt);odd=(f-fneg)/2
 v0=np.zeros_like(seed);v=np.zeros_like(xi);chk=np.zeros(len(seed))
 for t,w in zip(nodes,weights):
   c,s=np.cos(t),np.sin(t)
   _,a,b=value_gradient(px+c*sh+s*eta,pz+c*xh+s*probe,dt)
   v0+=.5*w*s*a;v+=.5*w*s*b
   chk+=.5*w*(dot(s*sh-c*eta,a)+np.sum(dot(s*xh-c*probe,b),axis=0))
 return odd,v0,v,float(np.max(abs(chk-odd))),f
def run(seed,n=8,dt=.0005):
 rng=np.random.default_rng(seed);steps=round(.016/dt);frame=round(.004/dt);begin=time.time();out=[];maxerr=0.
 for i in range(0,n,4):
  b=min(n-i,4);x0=realnoise(rng,b);xi=np.array([realnoise(rng,b)for _ in range(steps)])
  S,v0,V=split(x0,xi,dt);_,g0,g=scoregrad(x0,xi,dt);R=dot(g0,v0)+np.sum(dot(g,V),axis=0)
  z2=.5*(S*S-R);odd,u0,U,err,F=control(x0,xi,dt,rng);maxerr=max(maxerr,err)
  w0=(1+.5*S[:,None])*v0;W=(1+.5*S[None,:,None])*V
  X=x0/np.sqrt(q);X[:,61]+=.824;h=np.stack([w0,w0+u0])/np.sqrt(q)
  Z=np.ones(b);zlift=np.stack([S+z2,S+z2+odd]);eta=realnoise(rng,b)[:,obs]
  for j in range(steps):
   XF=fields(X);KXF=fields(X*K);HF=fields(h);KHF=fields(h*K)
   B=-(1+K)*X+.02*(modes(XF*KXF)-.5*K*modes(XF*XF))-modes(XF**3)/6
   DB=-(1+K)*h+.02*(modes(HF*KXF[None]+XF[None]*KHF)-K*modes(XF[None]*HF))-.5*modes(XF[None]**2*HF)
   v=vel(X,'U-Plo-Slo');v*=np.minimum(1,5/np.maximum(np.linalg.norm(v,axis=1),1e-30))[:,None]
   theta=-np.sqrt(2*dt)*v;Z*=np.exp(dot(theta,xi[j])-.5*dot(theta,theta))
   X=X+dt*B+np.sqrt(2*dt)*xi[j];h=h+dt*DB+np.sqrt(2*dt)*np.stack([W[j],W[j]+U[j]])
   if (j+1)%frame==0:
     eta=realnoise(rng,b)[:,obs];zlift+=dot(-h[:,:,obs]/np.sqrt(nu),eta[None])
  out.append(np.column_stack([Z-1,Z-1-zlift[0],Z-1-zlift[1],F,F-odd]))
 x=np.concatenate(out);ret=dict(scope='Gaussian-start nonlinear Euler diagnostic; exact odd endpoint tangent null in continuum quadrature, numeric integration error recorded',seed=seed,n=n,raw_MSE=float(np.mean(x[:,0]**2)),product_lift_MSE=float(np.mean(x[:,1]**2)),odd_lift_MSE=float(np.mean(x[:,2]**2)),remaining_poly_MSE=float(np.mean(x[:,3]**2)),remaining_even_MSE=float(np.mean(x[:,4]**2)),max_rotation_error=maxerr,elapsed=time.time()-begin)
 print(ret,flush=True);return ret
if __name__=='__main__':
 n=int(sys.argv[1])if len(sys.argv)>1 else 8
 out=[run(202612270330,n),run(202612270331,n)]
 (here/'odd_rem_lift.json').write_text(json.dumps(out,indent=2)+'\n')
