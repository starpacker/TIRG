"""Original Gaussian development polynomial: conditional component covariance and
analytic projection of low-Hodge linear score. Not physical stationary KL."""
import time,json
from pathlib import Path
import numpy as np
from pilot_forward import realnoise,dot,q,K,N,obs,nu,lin,features
from conditional_replica import camera_operator,projection
from second_poly import drift_D,vm,jvp,U
from ou_cubic_lift import split,scoregrad
here=Path(__file__).resolve().parent
def comp(seed,xi,dt):
 n=len(xi);b=len(seed);aO=np.exp(-q*dt);bO=np.sqrt(-np.expm1(-2*q*dt)/q);aE=1-q*dt;bE=np.sqrt(2*dt);c=-bE
 y=seed/np.sqrt(q);d=np.zeros_like(y);s0=np.zeros(b);s1=np.zeros(b);sU=np.zeros(b);A0=np.zeros(b)
 for j in range(n):
  V=vm(y);U0=U(y);L=V+jvp(y,d);D,xf,kxf=drift_D(y)
  s0+=c*dot(V,xi[j]);s1+=c*dot(L,xi[j]);sU+=c*dot(U0,xi[j]);A0+=dt*dot(V,V)
  d=aE*d+dt*D+(aE-aO)*y+(bE-bO)*xi[j];y=aO*y+bO*xi[j]
 S,v0,V=split(seed,xi,dt);_,g0,g=scoregrad(seed,xi,dt);R=dot(g0,v0)+np.sum(dot(g,V),axis=0)
 assert np.max(abs(S-sU))<1e-12
 return np.column_stack([s0-sU,s1-s0,.5*(s0*s0-sU*sU),.5*R-A0])
def linear_mats(dt,A,P):
 n=round(.016/dt);Aa=np.exp(-q[obs]*dt);bb=np.sqrt(-np.expm1(-2*q[obs]*dt)/q[obs]);Y=np.zeros((len(obs),n,n+1+5));E=np.zeros((n,n+1+5))
 for j in range(n):
  Y[:,j,0]=Aa**j/np.sqrt(q[obs])
  for k in range(j):Y[:,j,k+1]=bb*Aa**(j-1-k)
  E[j,j+1]=1
 H=np.sqrt(2*dt)*lin[obs,None,None]*(Y.transpose(0,2,1)@E+E.T@Y)/2
 Hc=P@H@P
 R=A@A.transpose(0,2,1)
 W=np.linalg.solve(R,A@H@A.transpose(0,2,1))
 W=np.linalg.solve(R,W.transpose(0,2,1)).transpose(0,2,1)
 W=(W+W.transpose(0,2,1))/2
 Rev=W[:,::-1,::-1]
 sym=(W+Rev)/2;anti=(W-Rev)/2
 # both conjugates present (each positive pair contributes 4 times its circular variance).
 def rms(K):
  T=R@K
  return 2*float(np.sum(T*T.transpose(0,2,1)))
 out=dict(total_variance=rms(W),time_even_variance=rms(sym),time_odd_variance=rms(anti),positive_mode_lin=lin[obs[3:]].tolist(),trace_center=float(np.sum(np.trace(Hc,axis1=1,axis2=2))))
 def test(C):
  val=np.einsum('btk,ktu,buk->bk',C.conj(),W,C).real
  trace=np.trace(R@W,axis1=1,axis2=2)
  return np.sum(val-trace[None],axis=1)
 return test,out
def run(seed,n_outer=64,n_pairs=8,dt=.0005):
 rng=np.random.default_rng(seed);n=round(.016/dt);A,P=camera_operator(dt);test,ana=linear_mats(dt,A,P);vals=[];analytic=[];begin=time.time()
 for i in range(0,n_outer,8):
  b=min(8,n_outer-i);x=realnoise(rng,b);z=np.array([realnoise(rng,b)for _ in range(n)]);eta=np.array([realnoise(rng,b)[:,obs]for _ in range(5)])
  sp,xp,ep=projection(x,z,eta,'camera',P);C=(A@np.concatenate([x[None,:,obs],z[:,:,obs],eta],axis=0).transpose(2,0,1)).transpose(2,1,0);analytic.append(test(C))
  H=[]
  for r in range(n_pairs):
   hx=realnoise(rng,b);hz=np.array([realnoise(rng,b)for _ in range(n)]);he=np.array([realnoise(rng,b)[:,obs]for _ in range(5)])
   p0,p1,pe=projection(hx,hz,he,'camera',P);h0=hx-p0;h1=hz-p1
   H.append(.5*(comp(sp+h0,xp+h1,dt)+comp(sp-h0,xp-h1,dt)))
  vals.append(np.array(H).transpose(1,0,2))
  if (i+b)%32==0:print(i+b,'seconds',time.time()-begin,flush=True)
 V=np.concatenate(vals);pred=np.concatenate(analytic);s=V.sum(axis=1)
 gram=(np.einsum('bi,bj->bij',s,s)-np.einsum('bki,bkj->bij',V,V))/(n_pairs*(n_pairs-1))
 # analytic replacement of first term removes its probe noise, preserving conditional mean.
 W=V.copy();W[:,:,0]=pred[:,None]
 z=W.sum(axis=2);mm=((z.sum(axis=1))**2-(z*z).sum(axis=1))/(n_pairs*(n_pairs-1))
 ana['sample_variance']=float(np.mean(pred*pred))
 ana['mc_minus_exact_conditional_first_MSE']=float(np.mean((V[:,:,0].mean(axis=1)-pred)**2))
 out=dict(scope='diagnostic Gaussian-OU camera conditional component Gram and analytic quadratic projection; nonstationary low-Hodge Euler expansion, not physical KL',names=['low_Hodge_base_minus_U','first_Picard_map','square_cross','Stein_clock_difference'],gram=gram.mean(axis=0).tolist(),gram_SE=(gram.std(axis=0,ddof=1)/np.sqrt(n_outer)).tolist(),total=float(gram.mean(axis=0).sum()),total_SE=float(gram.sum(axis=(1,2)).std(ddof=1)/np.sqrt(n_outer)),analytic_linear=ana,analytic_replaced_total=float(mm.mean()),analytic_replaced_SE=float(mm.std(ddof=1)/np.sqrt(n_outer)),outer=n_outer,antithetic_pairs=n_pairs,elapsed=time.time()-begin)
 (here/'conditional_components.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/'conditional_components.npz',values=V,pred=pred)
 print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__':run(202612270340)
