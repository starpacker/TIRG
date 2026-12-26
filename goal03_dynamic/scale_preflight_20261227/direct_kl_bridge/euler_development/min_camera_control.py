"""Restricted minimum-norm true Euler camera tangent lift.
30 orthonormal initial+block Gaussian directions, independent measurement noise.
Correct divergence via analytic coefficient JVP and independent trace probes.
Diagnostic Gaussian initial, low-Hodge model, not stationary KL.
"""
import os,sys,time,json
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from pathlib import Path
from pilot_forward import realnoise,fields,modes,dot,vel,K,q,N,obs,nu,cam
from ou_cubic_lift import split,scoregrad
here=Path(__file__).resolve().parent
# Canonical real projection on 3 conjugate mode pairs.
basis=np.zeros((6,N),complex)
for i,k in enumerate(cam):
 basis[2*i,k]=basis[2*i,122-k]=1/np.sqrt(2)
 basis[2*i+1,k]=1j/np.sqrt(2);basis[2*i+1,122-k]=-1j/np.sqrt(2)
ns=np.array([nu[list(obs).index(k)]for k in cam for _ in (0,1)])
sig=np.tile(ns,5);ds=30
def robs(X):
 return np.einsum('...n,kn->...k',X,basis.conj()).real
def bdirs(n):
 # 6 initial and 6 block-constant source coordinates per frame interval.
 f0=np.zeros((ds,N),complex);f0[:6]=basis
 f=np.zeros((n,ds,N),complex);m=n//4
 for j in range(n):f[j,6+6*(j//m):12+6*(j//m)]=basis/np.sqrt(m)
 return f0,f
def drift(X):
 XF=fields(X);KXF=fields(X*K)
 B=-(1+K)*X+.02*(modes(XF*KXF)-.5*K*modes(XF*XF))-modes(XF**3)/6
 return B,XF,KXF
def D(H,XF,KXF):
 HF=fields(H);KHF=fields(H*K)
 return -(1+K)*H+.02*(modes(HF*KXF+XF*KHF)-K*modes(XF*HF))-.5*modes(XF**2*HF)
def D2(H,Y,XF):
 HF=fields(H);KHF=fields(H*K);YF=fields(Y);KYF=fields(Y*K)
 return .02*(modes(HF*KYF+YF*KHF)-K*modes(HF*YF))-modes(XF*HF*YF)
def base_control(seed,xi,dt):
 S,v0,V=split(seed,xi,dt);_,g0,g=scoregrad(seed,xi,dt);R=dot(g0,v0)+np.sum(dot(g,V),axis=0)
 v0=v0*(1+.5*S[:,None]);V=V*(1+.5*S[None,:,None])
 return S+.5*(S*S-R),S,v0,V,g0,g
def control_jvp(seed,xi,d0,d,S,g0,g,dt):
 # v0 quadratic, symmetric difference exact (up to floating error)
 _,p0,p=split(seed,xi,dt)
 _,pp0,pp=split(seed+d0,xi+d,dt);_,pm0,pm=split(seed-d0,xi-d,dt)
 dp0=(pp0-pm0)/2;dp=(pp-pm)/2
 dS=dot(g0,d0)+np.sum(dot(g,d),axis=0)
 return (1+.5*S[:,None])*dp0+.5*dS[:,None]*p0,(1+.5*S[None,:,None])*dp+.5*dS[None,:,None]*p
def forward(seed,xi,eta,dt,base=None,store=True):
 n,b,N0=xi.shape;frame=n//4;f0,f=bdirs(n)
 if base is None:base=base_control(seed,xi,dt)
 z,S,v0,V,g0,g=base
 X=seed/np.sqrt(q);X[:,61]+=.824
 H=np.broadcast_to(f0[:,None,:]/np.sqrt(q),(ds,b,N)).copy()
 hv=v0/np.sqrt(q)
 A=[robs(H).transpose(1,2,0)];r=[robs(hv)];Z=np.ones(b);states=[]
 for j in range(n):
  B,XF,KXF=drift(X)
  if store:states.append((XF,KXF,H,hv))
  model=vel(X,'U-Plo-Slo');model*=np.minimum(1,5/np.maximum(np.linalg.norm(model,axis=1),1e-30))[:,None]
  theta=-np.sqrt(2*dt)*model;Z*=np.exp(dot(theta,xi[j])-.5*dot(theta,theta))
  X=X+dt*B+np.sqrt(2*dt)*xi[j]
  H=H+dt*D(H,XF[None],KXF[None])+np.sqrt(2*dt)*f[j,:,None,:]
  hv=hv+dt*D(hv,XF,KXF)+np.sqrt(2*dt)*V[j]
  if (j+1)%frame==0:A.append(robs(H).transpose(1,2,0));r.append(robs(hv))
 A=np.concatenate(A,axis=1);r=np.concatenate(r,axis=1);M=A@A.transpose(0,2,1)+np.diag(sig)[None]
 h=np.linalg.solve(M,r[...,None])[...,0];c=-np.einsum('bij,bi->bj',A,h);ga=-np.sqrt(sig)*h
 assert np.max(abs(np.einsum('bij,bj->bi',A,c)+np.sqrt(sig)*ga+r))<1e-10
 cost=np.sum(c*c+ga*ga,axis=1);oldcost=np.sum(r*r/sig,axis=1)
 assert np.max(cost-oldcost)<1e-12
 return dict(z=z,S=S,g0=g0,g=g,v0=v0,V=V,A=A,r=r,M=M,h=h,c=c,ga=ga,Z=Z,states=states,cost=cost,oldcost=oldcost,f0=f0,f=f,base=base)
def jvp_c(seed,xi,dt,res,probe):
 b=len(seed);frame=len(xi)//4;f0,f=res['f0'],res['f']
 d0=np.einsum('bl,ln->bn',probe,f0);d=np.einsum('bl,jln->jbn',probe,f)
 dv0,dv=control_jvp(seed,xi,d0,d,res['S'],res['g0'],res['g'],dt)
 dH=np.zeros((ds,b,N),complex);dhv=dv0/np.sqrt(q)
 dA=[robs(dH).transpose(1,2,0)];dr=[robs(dhv)]
 for j,(XF,KXF,H,hv) in enumerate(res['states']):
  xr=np.einsum('bl,lbn->bn',probe,H)
  dH=dH+dt*(D(dH,XF[None],KXF[None])+D2(H,xr[None],XF[None]))
  dhv=dhv+dt*(D(dhv,XF,KXF)+D2(hv,xr,XF))+np.sqrt(2*dt)*dv[j]
  if (j+1)%frame==0:dA.append(robs(dH).transpose(1,2,0));dr.append(robs(dhv))
 dA=np.concatenate(dA,axis=1);dr=np.concatenate(dr,axis=1)
 A=res['A'];h=res['h']
 dM=dA@A.transpose(0,2,1)+A@dA.transpose(0,2,1)
 dh=np.linalg.solve(res['M'],(dr-np.einsum('bij,bj->bi',dM,h))[...,None])[...,0]
 dc=-np.einsum('bij,bi->bj',dA,h)-np.einsum('bij,bi->bj',A,dh)
 return dc,d0,d
def run(seed,n=16,dt=.0005,probes=4,exact_trace=False):
 rng=np.random.default_rng(seed);steps=round(.016/dt);m=steps//4;begin=time.time();chunks=[];errmax=0.;cond=[];probevar=[]
 for start in range(0,n,4):
  b=min(4,n-start);x=realnoise(rng,b);xi=np.array([realnoise(rng,b)for _ in range(steps)])
  eta=np.array([robs(realnoise(rng,b))for _ in range(5)]).transpose(1,0,2).reshape(b,30)
  r=forward(x,xi,eta,dt)
  trace=[]
  for l in range(ds if exact_trace else probes):
   if exact_trace:probe=np.broadcast_to(np.eye(ds)[l],(b,ds)).copy()
   else:probe=rng.choice([-1.,1.],size=(b,ds))
   dc,d0,d=jvp_c(x,xi,dt,r,probe)
   trace.append(np.sum(dc*probe,axis=1))
   if start==0 and l==0:
    eps=1e-5
    rp=forward(x+eps*d0,xi+eps*d,eta,dt,store=False)
    rm=forward(x-eps*d0,xi-eps*d,eta,dt,store=False)
    errmax=max(errmax,float(np.max(abs(dc-(rp['c']-rm['c'])/(2*eps)))))
  trace=np.array(trace)
  tr=trace.sum(axis=0)if exact_trace else trace.mean(axis=0)
  if not exact_trace:probevar.extend(np.var(trace,axis=0,ddof=1)/probes)
  # Standard Gaussian coordinates in B basis.
  W=np.concatenate([robs(x)]+[robs(xi[j*m:(j+1)*m]).sum(axis=0)/np.sqrt(m)for j in range(4)],axis=1)
  z=r['z']+np.sum(W*r['c'],axis=1)+np.sum(eta*r['ga'],axis=1)-tr
  zold=r['z']-np.sum(eta*r['r']/np.sqrt(sig),axis=1)
  raw=r['Z']-1
  chunks.append(np.column_stack([raw,raw-zold,raw-z,r['oldcost'],r['cost'],z,zold,tr]))
  cond.extend(np.linalg.cond(r['M']).tolist())
  print(seed,start+b,'elapsed',round(time.time()-begin,2),flush=True)
 x=np.concatenate(chunks)
 ret=dict(scope='Gaussian initial original drift Euler, low Hodge model; restricted 30-dimensional source plus noise minimum-norm tangent control; trace probes diagnostic',seed=seed,n=n,dt=dt,probes=ds if exact_trace else probes,exact_trace=exact_trace,raw_MSE=float(np.mean(x[:,0]**2)),noise_only_product_lift_MSE=float(np.mean(x[:,1]**2)),minimum_norm_lift_MSE=float(np.mean(x[:,2]**2)),noise_only_control_norm_sq=float(np.mean(x[:,3])),min_control_norm_sq=float(np.mean(x[:,4])),mean_null=float(np.mean(x[:,5])),trace_probe_variance_mean=float(np.mean(probevar))if probevar else 0.,max_JVP_check_error=errmax,cond_M_max=max(cond),seconds=time.time()-begin)
 print(ret,flush=True);return ret
if __name__=='__main__':
 n=int(sys.argv[1])if len(sys.argv)>1 else 16;pr=int(sys.argv[2])if len(sys.argv)>2 else 4
 out=[run(202612270346,n,probes=pr),run(202612270347,n,probes=pr)]
 (here/f'min_camera_{n}_{pr}.json').write_text(json.dumps(out,indent=2)+'\n')
