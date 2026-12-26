"""Randomized rotation tangent control for degree<=6 second likelihood polynomial.
Auxiliary hidden Gaussian seeds: divergence trace cancels exactly on joint source.
Diagnostic Gaussian start original Euler, not physical stationary KL.
"""
import sys,os,time,json
import numpy as np
from pathlib import Path
from pilot_forward import realnoise,fields,modes,dot,vel,K,q,N,obs,hidden,nu
from ou_cubic_lift import split
from second_poly import polynomial
here=Path(__file__).resolve().parent
nodes,weights=np.polynomial.legendre.leggauss(8);nodes=(nodes+1)*np.pi/4;weights=weights*np.pi/4
def rotated_control(seed,xi,dt,rng,nprobe):
 # Fixed actual visible source coordinates, no camera noise in candidate polynomial.
 sp=seed.copy();sp[:,hidden]=0;xp=xi.copy();xp[:,:,hidden]=0
 sh=seed-sp;xh=xi-xp
 f=polynomial(seed,xi,dt,False)
 V0=np.zeros_like(seed);V=np.zeros_like(xi);end=np.zeros(len(seed));err=0.
 for r in range(nprobe):
    e=realnoise(rng,len(seed));e[:,obs]=0
    z=np.array([realnoise(rng,len(seed))for j in range(len(xi))]);z[:,:,obs]=0
    for sign in (1,-1):
      endval=polynomial(sp+sign*e,xp+sign*z,dt,False)
      end+=endval/(2*nprobe)
      chk=np.zeros(len(seed))
      for t,w in zip(nodes,weights):
        s,c=np.sin(t),np.cos(t);xseed=sp+c*sh+sign*s*e;xnoise=xp+c*xh+sign*s*z
        val,g0,g=polynomial(xseed,xnoise,dt)
        g0[:,obs]=0;g[:,:,obs]=0
        V0+=w*s*g0/(2*nprobe);V+=w*s*g/(2*nprobe)
        chk+=w*(dot(s*sh-sign*c*e,g0)+np.sum(dot(s*xh-sign*c*z,g),axis=0))
      err=max(err,float(np.max(abs(chk-(f-endval)))))
 return f,f-end,V0,V,err
def run(seed,n=32,dt=.0005,nprobe=4):
 rng=np.random.default_rng(seed);steps=round(.016/dt);frame=round(.004/dt)
 result=[];begin=time.time();err=0.
 for i in range(0,n,8):
  b=min(8,n-i);seed0=realnoise(rng,b);xi=np.array([realnoise(rng,b)for j in range(steps)])
  S,v0,V=split(seed0,xi,dt)
  F,z2,v20,V2,e=rotated_control(seed0,xi,dt,rng,nprobe);err=max(err,e)
  X=seed0/np.sqrt(q);X[:,61]+=.824;hs=np.stack([v0/np.sqrt(q),(v0+v20)/np.sqrt(q)])
  Z=np.ones(b);zlift=np.stack([S,S+z2]);sumh=np.zeros((2,b))
  eta=realnoise(rng,b)[:,obs]
  for j in range(steps):
    XF=fields(X);KXF=fields(X*K);HF=fields(hs);KHF=fields(hs*K)
    B=-(1+K)*X+.02*(modes(XF*KXF)-.5*K*modes(XF*XF))-modes(XF**3)/6
    DB=-(1+K)*hs+.02*(modes(HF*KXF[None]+XF[None]*KHF)-K*modes(XF[None]*HF))-.5*modes(XF[None]**2*HF)
    v=vel(X,'U-Plo-Slo');norm=np.linalg.norm(v,axis=1);v*=np.minimum(1,5/np.maximum(norm,1e-30))[:,None]
    theta=-np.sqrt(2*dt)*v;Z*=np.exp(dot(theta,xi[j])-.5*dot(theta,theta))
    X=X+dt*B+np.sqrt(2*dt)*xi[j]
    hs=hs+dt*DB+np.sqrt(2*dt)*np.stack([V[j],V[j]+V2[j]])
    if (j+1)%frame==0:
      eta=realnoise(rng,b)[:,obs]
      corr=dot(-hs[:,:,obs]/np.sqrt(nu),eta[None]);zlift+=corr
      sumh+=np.sum(abs(hs[:,:,obs])**2/nu,axis=-1)
  result.append(np.column_stack([Z-1,Z-1-S,Z-1-S-F,Z-1-zlift[0],Z-1-zlift[1],F-z2,sumh.T]))
 x=np.concatenate(result);ret=dict(scope='Gaussian-start nonlinear Euler diagnostic; auxiliary rotation conditional-null expected over independent hidden Gaussian probes; no physical KL',seed=seed,n=n,dt=dt,nprobe=nprobe,raw_MSE=float(np.mean(x[:,0]**2)),invalid_cubic_only_subtraction_MSE=float(np.mean(x[:,1]**2)),polynomial_approximation_error_MSE=float(np.mean(x[:,2]**2)),cubic_lifted_MSE=float(np.mean(x[:,3]**2)),second_lifted_MSE=float(np.mean(x[:,4]**2)),conditional_probe_mean_MSE=float(np.mean(x[:,5]**2)),compensation_variance_price=[float(y)for y in np.mean(x[:,6:8],axis=0)],max_rotation_identity_error=err,seconds=time.time()-begin)
 print(ret,flush=True);return ret
if __name__=='__main__':
 n=int(sys.argv[1])if len(sys.argv)>1 else 16
 probes=int(sys.argv[2])if len(sys.argv)>2 else 2
 out=[run(202612270327,n,nprobe=probes),run(202612270328,n,nprobe=probes)]
 (here/f'second_lift_{n}_{probes}.json').write_text(json.dumps(out,indent=2)+'\n')
