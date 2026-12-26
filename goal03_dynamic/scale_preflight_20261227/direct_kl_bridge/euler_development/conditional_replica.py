"""Paired Gaussian conditional projection diagnostics of remaining second-order polynomial.
Exact linear OU camera conditional sampler; no nonlinear physical conditional density or formal risk.
"""
import sys,time,json
from pathlib import Path
import numpy as np
from pilot_forward import realnoise,q,N,obs,nu,cam,dot,features
from rem_parity import rem
here=Path(__file__).resolve().parent
def camera_operator(dt=.0005):
 n=round(.016/dt);frame=round(.004/dt);Ts=np.arange(5)*frame
 # Gaussian per complex mode independent, same real projection acts on both real coordinates.
 a=np.exp(-q[obs]*dt);b=np.sqrt(-np.expm1(-2*q[obs]*dt)/q[obs]);A=np.zeros((len(obs),5,n+1+5))
 for j,t in enumerate(Ts):
  A[:,j,0]=a**t/np.sqrt(q[obs])
  for k in range(t):A[:,j,k+1]=a**(t-1-k)*b
  A[:,j,n+1+j]=np.sqrt(nu)
 R=A@A.transpose(0,2,1)
 P=A.transpose(0,2,1)@np.linalg.solve(R,A)
 assert np.max(abs(P-P@P))<1e-12
 return A,P
def projection(seed,xi,eta,mode,P):
 sp=np.zeros_like(seed);xp=np.zeros_like(xi);ep=np.zeros_like(eta)
 if mode=='whole_visible':
  sp[:,obs]=seed[:,obs];xp[:,:,obs]=xi[:,:,obs];ep=eta.copy()
 else:
  X=np.concatenate([seed[None,:,obs],xi[:,:,obs],eta],axis=0).transpose(2,0,1)
  Y=P@X
  Y=Y.transpose(1,2,0)
  sp[:,obs]=Y[0];xp[:,:,obs]=Y[1:len(xi)+1];ep=Y[len(xi)+1:]
 return sp,xp,ep
def run(mode,seed,n_outer=128,n_pairs=8,dt=.0005):
 rng=np.random.default_rng(seed);n=round(.016/dt);A,P=camera_operator(dt);rows=[];feats=[];rawmeans=[];begin=time.time()
 for i in range(0,n_outer,8):
  b=min(8,n_outer-i)
  x=realnoise(rng,b);z=np.array([realnoise(rng,b)for _ in range(n)]);eta=np.array([realnoise(rng,b)[:,obs]for _ in range(5)])
  sp,xp,ep=projection(x,z,eta,mode,P)
  C=(A @ np.concatenate([x[None,:,obs],z[:,:,obs],eta],axis=0).transpose(2,0,1)).transpose(2,1,0)
  feats.append(features(C))
  H=[]
  for r in range(n_pairs):
   hx=realnoise(rng,b);hz=np.array([realnoise(rng,b)for _ in range(n)]);he=np.array([realnoise(rng,b)[:,obs]for _ in range(5)])
   p0,p1,pe=projection(hx,hz,he,mode,P)
   h0=hx-p0;h1=hz-p1
   # antithetic pair in the conditional unobserved Gaussian subspace
   w=.5*(rem(sp+h0,xp+h1,dt)+rem(sp-h0,xp-h1,dt))
   H.append(w)
  rows.append(np.array(H).T)
  if (i+b)%32==0:print(mode,i+b,'elapsed',time.time()-begin,flush=True)
 V=np.concatenate(rows);X=np.concatenate(feats)
 def summary(W):
  n=W.shape[1];cross=((W.sum(axis=1))**2-(W*W).sum(axis=1))/(n*(n-1))
  return {'conditional_mean_squared_unbiased_estimate':float(cross.mean()),'diagnostic_standard_error':float(cross.std(ddof=1)/np.sqrt(len(W))),'mean_conditional_probe_variance':float(np.mean(W.var(axis=1,ddof=1))),'mean_replica_squared':float(np.mean(W**2))}
 allres=summary(V)
 # Held diagnostic outer half with four predetermined camera moment features, no positive f claim.
 h=len(V)//2;s=X[:h].std(axis=0);c=X[:h].mean(axis=0)
 AA=(X[:h]-c)/s;BB=(X[h:]-c)/s
 coef=np.linalg.lstsq(AA,V[:h].mean(axis=1),rcond=1e-10)[0]
 fitted=summary(V[h:]-(BB@coef)[:,None]);baseline=summary(V[h:])
 ret=dict(scope='conditional projection under exact linear Gaussian OU movie only; degree-six development polynomial, no physical law or KL',mode=mode,seed=seed,outer=n_outer,antithetic_pairs=n_pairs,all=allres,held_without_visible_fit=baseline,held_with_sparse_fit=fitted,weights=coef.tolist(),seconds=time.time()-begin)
 (here/f'conditional_replica_{mode}.json').write_text(json.dumps(ret,indent=2)+'\n')
 np.savez_compressed(here/f'conditional_replica_{mode}.npz',values=V,features=X)
 print(json.dumps(ret,indent=2),flush=True)
if __name__=='__main__':
 mode=sys.argv[1]if len(sys.argv)>1 else 'camera'
 n=int(sys.argv[2])if len(sys.argv)>2 else 64
 pairs=int(sys.argv[3])if len(sys.argv)>3 else 8
 run(mode,202612270336 if mode=='camera'else 202612270337,n,pairs)
