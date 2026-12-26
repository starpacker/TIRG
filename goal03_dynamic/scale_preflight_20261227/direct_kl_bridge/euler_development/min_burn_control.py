"""Minimum-norm camera tangent controls with finite nonlinear Gaussian past.
30 fixed driving directions: OU-weighted last-past visible coordinates, then
four visible movie innovation blocks. Exact tangent/JVP for discrete scheme.
Not stationary continuum or KL certificate."""
import time,json,sys
from pathlib import Path
import numpy as np
from pilot_forward import realnoise,dot,vel,K,q,N,obs,nu,cam
from min_camera_control import basis,robs,bdirs,drift,D,D2,base_control,control_jvp,sig,ds
here=Path(__file__).resolve().parent
def run(seed,n=8,dtburn=.01,burn=6.,dt=.0005,probes=4):
 rng=np.random.default_rng(seed);M=round(burn/dtburn);steps=round(.016/dt);frame=steps//4
 a=np.exp(-q*dtburn);bb=-np.expm1(-q*dtburn)/q;cc=np.sqrt(-np.expm1(-2*q*dtburn)/q)
 L=min(20,M);ks=np.array([k for k in cam for _ in (0,1)])
 weights=np.array([cc[ks]*np.sqrt(q[ks])*a[ks]**(L-1-j) for j in range(L)])
 mass=np.linalg.norm(weights,axis=0);weights/=mass
 pastB=weights[:,:,None]*basis[None]
 _,f=bdirs(steps);begin=time.time();rows=[];cond=[];probevars=[];errmax=0.
 for start in range(0,n,4):
  b=min(4,n-start);xinit=realnoise(rng,b);X=xinit/np.sqrt(q);X[:,61]+=.824;Y=xinit/np.sqrt(q)
  past=[];Bsource=np.zeros((b,ds))
  for j in range(M):
   B,XF,KXF=drift(X);past.append((XF,KXF));y=X.copy();y[:,61]-=.824;D0=B+q*y
   xi=realnoise(rng,b);y=a*y+bb*D0+cc*xi;X=y.copy();X[:,61]+=.824;Y=a*Y+cc*xi
   if j>=M-L:Bsource[:,:6]+=np.einsum('bn,ln->bl',xi,pastB[j-(M-L)].conj()).real
  z0=Y*np.sqrt(q);xi=np.array([realnoise(rng,b)for _ in range(steps)])
  eta=np.array([robs(realnoise(rng,b))for _ in range(5)]).transpose(1,0,2).reshape(b,30)
  z,S,v0,V,g0,g=base_control(z0,xi,dt)
  hv=a**M*v0/np.sqrt(q);HB=np.zeros((ds,b,N),complex);last=[]
  for j,(XF,KXF) in enumerate(past):
   old=hv;dH=D(hv,XF,KXF)+q*hv
   hv=a*hv+bb*dH+cc*cc*np.sqrt(q)*a**(M-1-j)*v0
   if j>=M-L:
    W=pastB[j-(M-L)];last.append((HB[:6].copy(),old.copy()))
    dHB=D(HB[:6],XF[None],KXF[None])+q*HB[:6]
    HB[:6]=a*HB[:6]+bb*dHB+cc*W[:,None]
  A=[robs(HB).transpose(1,2,0)];r=[robs(hv)];Z=np.ones(b);movie=[]
  for j in range(steps):
   B,XF,KXF=drift(X);movie.append((XF,KXF,HB,hv))
   model=vel(X,'U-Plo-Slo');model*=np.minimum(1,5/np.maximum(np.linalg.norm(model,axis=1),1e-30))[:,None]
   theta=-np.sqrt(2*dt)*model;Z*=np.exp(dot(theta,xi[j])-.5*dot(theta,theta))
   X=X+dt*B+np.sqrt(2*dt)*xi[j]
   HB=HB+dt*D(HB,XF[None],KXF[None])+np.sqrt(2*dt)*f[j,:,None]
   hv=hv+dt*D(hv,XF,KXF)+np.sqrt(2*dt)*V[j]
   if (j+1)%frame==0:A.append(robs(HB).transpose(1,2,0));r.append(robs(hv))
  A=np.concatenate(A,axis=1);r=np.concatenate(r,axis=1)
  Gram=A@A.transpose(0,2,1)+np.diag(sig)[None];h=np.linalg.solve(Gram,r[...,None])[...,0];c=-np.einsum('bij,bi->bj',A,h);ga=-np.sqrt(sig)*h
  assert np.max(abs(np.einsum('bij,bj->bi',A,c)+np.sqrt(sig)*ga+r))<1e-10
  cost=np.sum(c*c+ga*ga,axis=1);oldcost=np.sum(r*r/sig,axis=1);assert np.max(cost-oldcost)<1e-12
  cond.extend(np.linalg.cond(Gram).tolist())
  Bsource[:,6:]=np.concatenate([robs(xi[j*frame:(j+1)*frame]).sum(axis=0)/np.sqrt(frame)for j in range(4)],axis=1)
  tr=[]
  for rp in range(probes):
   probe=rng.choice([-1.,1.],size=(b,ds))
   # reduced OU seed isometry: adjoint truncation mass in the past window
   d0=np.einsum('bl,ln->bn',probe[:,:6]*mass[None],basis)
   d=np.einsum('bl,jln->jbn',probe,f)
   dv0,dv=control_jvp(z0,xi,d0,d,S,g0,g,dt)
   dh=a**M*dv0/np.sqrt(q);dHB=np.zeros((ds,b,N),complex)
   for j,(XF,KXF) in enumerate(past):
    dhN=a*dh+bb*(D(dh,XF,KXF)+q*dh)+cc*cc*np.sqrt(q)*a**(M-1-j)*dv0
    if j>=M-L:
     H0,h0=last[j-(M-L)]
     xr=np.einsum('bl,lbn->bn',probe[:,:6],H0)
     dhN+=bb*D2(h0,xr,XF)
     dHB[:6]=a*dHB[:6]+bb*(D(dHB[:6],XF[None],KXF[None])+q*dHB[:6]+D2(H0,xr[None],XF[None]))
    dh=dhN
   dA=[robs(dHB).transpose(1,2,0)];dr=[robs(dh)]
   for j,(XF,KXF,HB,hv) in enumerate(movie):
    xr=np.einsum('bl,lbn->bn',probe,HB)
    dHB=dHB+dt*(D(dHB,XF[None],KXF[None])+D2(HB,xr[None],XF[None]))
    dh=dh+dt*(D(dh,XF,KXF)+D2(hv,xr,XF))+np.sqrt(2*dt)*dv[j]
    if (j+1)%frame==0:dA.append(robs(dHB).transpose(1,2,0));dr.append(robs(dh))
   dA=np.concatenate(dA,axis=1);dr=np.concatenate(dr,axis=1)
   dM=dA@A.transpose(0,2,1)+A@dA.transpose(0,2,1)
   dhc=np.linalg.solve(Gram,(dr-np.einsum('bij,bj->bi',dM,h))[...,None])[...,0]
   dc=-np.einsum('bij,bi->bj',dA,h)-np.einsum('bij,bi->bj',A,dhc)
   tr.append(np.sum(dc*probe,axis=1))
  tr=np.array(tr);probevars.extend(np.var(tr,axis=0,ddof=1)/probes)
  zmin=z+np.sum(Bsource*c,axis=1)+np.sum(eta*ga,axis=1)-tr.mean(axis=0)
  zold=z-np.sum(eta*r/np.sqrt(sig),axis=1)
  raw=Z-1
  rows.append(np.column_stack([raw,raw-zold,raw-zmin,oldcost,cost,zmin]))
  print(seed,start+b,'elapsed',round(time.time()-begin,2),flush=True)
 x=np.concatenate(rows)
 ret=dict(scope='finite six-unit numerical burn, Gaussian-source pullback plus restricted minimum-norm tangent, trace probes diagnostic; not stationary continuum',seed=seed,n=n,dtburn=dtburn,burn=burn,movie_dt=dt,past_control_steps=L,probes=probes,raw_MSE=float(np.mean(x[:,0]**2)),noise_only_MSE=float(np.mean(x[:,1]**2)),min_norm_MSE=float(np.mean(x[:,2]**2)),noise_only_compensation_norm_sq=float(np.mean(x[:,3])),min_compensation_norm_sq=float(np.mean(x[:,4])),mean_null=float(np.mean(x[:,5])),trace_probe_variance_mean=float(np.mean(probevars)),cond_max=max(cond),seconds=time.time()-begin)
 print(ret,flush=True);return ret
if __name__=='__main__':
 n=int(sys.argv[1])if len(sys.argv)>1 else 8
 out=[run(202612270350,n),run(202612270351,n)]
 (here/'min_burn_control.json').write_text(json.dumps(out,indent=2)+'\n')
