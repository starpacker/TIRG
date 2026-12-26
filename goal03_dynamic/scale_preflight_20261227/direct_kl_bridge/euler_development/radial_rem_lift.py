"""Deterministic hidden radial inverse with unbiased Hutchinson trace.
Degree-six polynomial uses 3 Gauss nodes and 7-point exact second derivative stencil.
Diagnostic low-Hodge Gaussian-start Euler only.
"""
import sys,time,json
from pathlib import Path
import numpy as np
from pilot_forward import realnoise,fields,modes,dot,vel,K,q,N,obs,hidden,nu
from ou_cubic_lift import split,scoregrad
from rem_parity import rem
from rem_grad import value_gradient
here=Path(__file__).resolve().parent
nodes,weights=np.polynomial.legendre.leggauss(3);nodes=(nodes+1)/2;weights=weights/2
def rademacher(rng,b):
 r=rng.choice([-1.,1.],size=(b,N));x=np.empty((b,N),complex)
 x[:,61]=r[:,61];x[:,62:]=(r[:,62:]+1j*r[:,60::-1])/np.sqrt(2);x[:,:61]=x[:,62:][:,::-1].conj()
 x[:,obs]=0
 return x
def control(seed,xi,dt,rng,nprobe):
 px=seed.copy();px[:,hidden]=0;pz=xi.copy();pz[:,:,hidden]=0
 sh=seed-px;xh=xi-pz;F=rem(seed,xi,dt);F0=rem(px,pz,dt)
 v0=np.zeros_like(seed);V=np.zeros_like(xi);E=[];trace=np.zeros((nprobe,len(seed)))
 probes=[(rademacher(rng,len(seed)),np.array([rademacher(rng,len(seed))for _ in range(len(xi))]))for _ in range(nprobe)]
 eps=.5;weights2=[2,-27,270,-490,270,-27,2]
 for t,w in zip(nodes,weights):
   a=px+t*sh;b=pz+t*xh
   f,g0,g=value_gradient(a,b,dt);v0+=w*g0;V+=w*g;E.append(w*(dot(sh,g0)+np.sum(dot(xh,g),axis=0)))
   for j,(r,s)in enumerate(probes):
    vals=[f if k==0 else rem(a+k*eps*r,b+k*eps*s,dt) for k in range(-3,4)]
    hess=sum(w0*f0 for w0,f0 in zip(weights2,vals))/(180*eps*eps)
    trace[j]+=w*t*hess
 err=float(np.max(abs(sum(E)-(F-F0))))
 z=F-F0-trace.mean(axis=0)
 return z,v0,V,err,trace
def run(seed,n=8,dt=.0005,nprobe=4):
 rng=np.random.default_rng(seed);steps=round(.016/dt);frame=round(.004/dt);begin=time.time();out=[];maxerr=0.
 for i in range(0,n,4):
  b=min(n-i,4);x0=realnoise(rng,b);xi=np.array([realnoise(rng,b)for _ in range(steps)])
  S,v0,V=split(x0,xi,dt);_,g0,g=scoregrad(x0,xi,dt);R=dot(g0,v0)+np.sum(dot(g,V),axis=0)
  z2=.5*(S*S-R);zr,u0,U,err,trace=control(x0,xi,dt,rng,nprobe);maxerr=max(maxerr,err)
  w0=(1+.5*S[:,None])*v0;W=(1+.5*S[None,:,None])*V
  X=x0/np.sqrt(q);X[:,61]+=.824;h=np.stack([w0,w0+u0])/np.sqrt(q)
  Z=np.ones(b);zlift=np.stack([S+z2,S+z2+zr]);eta=realnoise(rng,b)[:,obs]
  for j in range(steps):
   XF=fields(X);KXF=fields(X*K);HF=fields(h);KHF=fields(h*K)
   B=-(1+K)*X+.02*(modes(XF*KXF)-.5*K*modes(XF*XF))-modes(XF**3)/6
   DB=-(1+K)*h+.02*(modes(HF*KXF[None]+XF[None]*KHF)-K*modes(XF[None]*HF))-.5*modes(XF[None]**2*HF)
   v=vel(X,'U-Plo-Slo');v*=np.minimum(1,5/np.maximum(np.linalg.norm(v,axis=1),1e-30))[:,None]
   theta=-np.sqrt(2*dt)*v;Z*=np.exp(dot(theta,xi[j])-.5*dot(theta,theta))
   X=X+dt*B+np.sqrt(2*dt)*xi[j];h=h+dt*DB+np.sqrt(2*dt)*np.stack([W[j],W[j]+U[j]])
   if (j+1)%frame==0:
     eta=realnoise(rng,b)[:,obs];zlift+=dot(-h[:,:,obs]/np.sqrt(nu),eta[None])
  out.append(np.column_stack([Z-1,Z-1-zlift[0],Z-1-zlift[1],trace.T]))
 x=np.concatenate(out);ret=dict(scope='Gaussian-start nonlinear Euler diagnostic; radial homogeneous inverse trace unbiased under independent probes; not physical KL',seed=seed,n=n,probes=nprobe,raw_MSE=float(np.mean(x[:,0]**2)),product_lift_MSE=float(np.mean(x[:,1]**2)),radial_lift_MSE=float(np.mean(x[:,2]**2)),trace_probe_variance_mean=float(np.mean(np.var(x[:,3:],axis=1,ddof=1))/nprobe),max_radial_identity_error=maxerr,elapsed=time.time()-begin)
 print(ret,flush=True);return ret
if __name__=='__main__':
 n=int(sys.argv[1])if len(sys.argv)>1 else 8;p=int(sys.argv[2])if len(sys.argv)>2 else 4
 out=[run(202612270348,n,nprobe=p),run(202612270349,n,nprobe=p)]
 (here/'radial_rem_lift.json').write_text(json.dumps(out,indent=2)+'\n')
