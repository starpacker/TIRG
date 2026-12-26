"""OU cubic score exact Gaussian visible-null; lift to actual nonlinear Euler map
using camera noise compensation. Gaussian initial development pilot, not steady KL."""
import sys,os,json,time
import numpy as np
from pathlib import Path
import pilot_forward as p
from pilot_forward import realnoise,fields,modes,dot,vel,K,q,N,obs,hidden,nu,cam,idx,rows,a
import ctypes as ct
a.Uadj.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*4
here=Path(__file__).resolve().parent
def adj(y,x):
 y=np.ascontiguousarray(y);x=np.ascontiguousarray(x);out=np.empty_like(y)
 a.Uadj(len(y),len(rows),rows.ctypes.data,y.ctypes.data,x.ctypes.data,out.ctypes.data)
 return out
def U(y):
 x=y.copy();x[:,61]+=.824
 return vel(x,'U')
def scoregrad(seed,xi,dt):
 b=len(seed);n=len(xi);aa=np.exp(-q*dt);bb=np.sqrt(-np.expm1(-2*q*dt)/q)
 y=seed/np.sqrt(q);states=[];S=np.zeros(b)
 factor=-np.sqrt(2*dt)
 for j in range(n):
  states.append(y);S+=factor*dot(U(y),xi[j]);y=aa*y+bb*xi[j]
 lam=np.zeros_like(y);out=np.empty_like(xi)
 for j in range(n-1,-1,-1):
  out[j]=factor*U(states[j])+bb*lam
  lam=factor*adj(states[j],xi[j])+aa*lam
 return S,lam/np.sqrt(q),out
def split(seed,xi,dt):
 sp=seed.copy();sp[:,hidden]=0;xp=xi.copy();xp[:,:,hidden]=0
 ss=-seed+2*sp;xx=-xi+2*xp
 S,f,g=scoregrad(seed,xi,dt);_,f2,g2=scoregrad(ss,xx,dt);_,fp,gp=scoregrad(sp,xp,dt)
 # Gaussian hidden contraction of the visible-only evaluation, nonzero only for zero-mode U.
 hiddenmask=set(hidden.tolist())
 umean=-sum(float(r['u'])/q[int(r['i'])]for r in rows if int(r['k'])==61 and int(r['i']) in hiddenmask and int(r['i'])+int(r['j'])==122)
 Mg=np.zeros(N,complex);Mg[61]=-np.sqrt(2*dt)*umean
 G0=gp-Mg
 # hidden-degree modes of derivative quadratic: 0,1,2; inverse hidden OU gives 1,1/2,1/3.
 v0=fp+.25*(f-f2)+((f+f2)/2-fp)/3
 V=G0+.25*(g-g2)+((g+g2)/2-G0)/3
 v0[:,obs]=0;V[:,:,obs]=0
 return S,v0,V
def run(seed,n=256,dt=.0005):
 rng=np.random.default_rng(seed);steps=round(.016/dt);frame=round(.004/dt)
 result=[];begin=time.time();maxcross=0.
 for i in range(0,n,32):
  b=min(32,n-i);seed0=realnoise(rng,b);xi=np.array([realnoise(rng,b)for j in range(steps)])
  S,v0,V=split(seed0,xi,dt)
  X=seed0/np.sqrt(q);X[:,61]+=.824;h=v0/np.sqrt(q)
  Z=np.ones(b);zlift=S.copy();jvar=np.zeros(b);sumh=np.zeros(b)
  eta=realnoise(rng,b)[:,obs];assert np.max(abs(h[:,obs]))<1e-12
  for j in range(steps):
   XF=fields(X);KXF=fields(X*K);HF=fields(h);KHF=fields(h*K)
   B=-(1+K)*X+.02*(modes(XF*KXF)-.5*K*modes(XF*XF))-modes(XF**3)/6
   DB=-(1+K)*h+.02*(modes(HF*KXF+XF*KHF)-K*modes(XF*HF))-.5*modes(XF**2*HF)
   v=vel(X,'U-Plo-Slo');norm=np.linalg.norm(v,axis=1);v*=np.minimum(1,5/np.maximum(norm,1e-30))[:,None]
   theta=-np.sqrt(2*dt)*v;Z*=np.exp(dot(theta,xi[j])-.5*dot(theta,theta))
   X=X+dt*B+np.sqrt(2*dt)*xi[j];h=h+dt*DB+np.sqrt(2*dt)*V[j]
   if (j+1)%frame==0:
    eta=realnoise(rng,b)[:,obs]
    corr=dot(-h[:,obs]/np.sqrt(nu),eta);zlift+=corr
    sumh+=np.sum(abs(h[:,obs])**2/nu,axis=-1)
  result.append(np.column_stack([Z-1,Z-1-S,Z-1-zlift,S,zlift,sumh]))
 x=np.concatenate(result)
 r=dict(seed=seed,n=n,dt=dt,scope='same Gaussian start original nonlinear Euler forward; low-Hodge reverse model; OU cubic null lifted via exact camera noise compensation (diagnostic)',raw_MSE=float(np.mean(x[:,0]**2)),invalid_unlifted_score_subtraction_MSE=float(np.mean(x[:,1]**2)),lifted_null_residual_MSE=float(np.mean(x[:,2]**2)),cubic_null_MSE=float(np.mean(x[:,3]**2)),compensation_variance_price=float(np.mean(x[:,5])),mean_lifted_null=float(np.mean(x[:,4])),seconds=time.time()-begin)
 print(r,flush=True);return r
if __name__=='__main__':
 n=int(sys.argv[1])if len(sys.argv)>1 else 256
 results=[run(202612270312,n),run(202612270313,n)]
 (here/'ou_cubic_lift.json').write_text(json.dumps(results,indent=2)+'\n')
