"""Algebraic Gaussian control of already acquired static records; no physical integration.
Replay only the original RNG innovations. Convolution with the exact linear split kernel
is an auxiliary centered Gaussian polynomial control with known expectation, NOT new data.
No original nonlinear drift is evaluated; R6/confirmation/movie inputs unused.
"""
from pathlib import Path
import json, sys, hashlib
import numpy as np
from scipy.optimize import brentq
from scipy.signal import lfilter
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path.cwd()
dirs={4:"first_gate_R4_static_preflight_raw_20261230",5:"first_gate_R5_matched_raw_20261230"}
def cross(x,y):
 n=len(x);return (x.sum()*y.sum()-(x*y).sum())/(n*(n-1))
def cov_cv(q1,q2,y1,y2,anchor,ey12,var):
 x=q1-anchor;z=q2-anchor
 a=x.mean(0)-y1.mean(0);b=z.mean(0)-y2.mean(0)
 C=(x*z-y1*y2).mean(0)+ey12
 return C.mean()-cross(a,b)
def resp(q,b,y,anchor,m,R,H,lag,idx):
 q=q[:,idx];b=b[:,idx];y=y[:,idx];V=R**3
 ar=np.exp(-m*H);mu=m/R**2;bet=(1-ar)/mu;var=1/(R*m);v=var*(1-ar**2)
 innovation=q[1:]-q[:-1]-bet*b[:-1]
 assert np.max(abs(innovation-(y[1:]-ar*y[:-1])))<1e-12
 score=bet*innovation/v
 n=len(q)-lag
 S=np.concatenate([np.zeros((1,q.shape[1])),np.cumsum(score,axis=0)],axis=0)
 sumscore=S[lag:]-S[:-lag]
 q0=q[:n];qT=q[lag:];y0=y[:n];yT=y[lag:]
 # E initial measurable variable * future score = 0. Reference exact finite split response.
 ref=(1-ar**lag)/mu
 raw=((qT-q0)*sumscore).mean(0)
 end_cv=((qT-q0-yT+y0)*sumscore).mean(0)+ref
 # Exact drift response via martingale score/generator; reference bY=-mu*y;
 # subtract time-zero b-bY as predictable extra zero mean.
 direct=np.zeros((n,len(idx)));controlled=np.zeros_like(direct);baseline=np.zeros_like(direct)
 difference=b+mu*y
 for j in range(1,lag):
  part=S[j:j+n]-S[:n]
  direct+=b[j:j+n]*part
  controlled+=difference[j:j+n]*part
  baseline+=(difference[j:j+n]-difference[:n])*part
 drift=lag*bet+bet*direct.mean(0)
 drift_cv=ref+bet*controlled.mean(0)
 drift_cv_base=ref+bet*baseline.mean(0)
 # same endpoint windows for equal-time variance; symmetrize first and last
 fdt=V*(.5*(cov_cv(q0,q0,y0,y0,anchor,var,var)+cov_cv(qT,qT,yT,yT,anchor,var,var))-cov_cv(q0,qT,y0,yT,anchor,var*ar**lag,var))
 # exact expectation equality through dynamic score; fdt is time-even, not a response proof.
 d={k:val.tolist() for k,val in [('raw',raw),('end_cv',end_cv),('drift',drift),('drift_cv',drift_cv),('drift_cv_base',drift_cv_base)]}
 return dict(physical_T=lag*H*R**2,ref=float(ref),FDT_CV=float(fdt),chain=d,means={k:float(np.mean(v)) for k,v in d.items()},sd={k:float(np.std(v,ddof=1)) for k,v in d.items()})
rows=[]
for R,dirname in dirs.items():
 p=base/dirname; receipt=json.load(open(p/'RECEIPT.json'));d=np.load(p/'STATIC_DEVELOPMENT.npz')
 K=d['K'];N=len(K);i0=N//2;H=receipt['step_coarse'];seed=receipt['seed'];first=receipt['first_coarse_retained_step']
 assert K[i0]==0 and np.all(K==K[::-1]) and first==1334
 # Replay archived original raw Gaussian draws, no new seed and no nonlinear model evolver.
 rng=np.random.default_rng(seed)
 rr=rng.standard_normal((8001,4,N))
 z=np.empty(rr.shape,complex);z[:,:,i0]=rr[:,:,i0]
 z[:,:,i0+1:]=(rr[:,:,i0+1:]+1j*rr[:,:,:i0][:,:,::-1])/np.sqrt(2)
 z[:,:,:i0]=z[:,:,i0+1:][:,:,::-1].conj()
 for j,tau in enumerate(d['taus']):
  r=R**2*tau;u=R/3;g=.02*(R/3)**-.5
  def b_at(m):
   v=np.sum(1/(m+K));src=g*np.sum(K/(m+K))
   return brentq(lambda b:r*b+u*(b**3+3*b*v)/6-src,0.,40.)
  m=brentq(lambda m:m-r-u*(b_at(m)**2+np.sum(1/(m+K)))/2,.001,100.)
  lam=m+K; a=np.exp(-lam*H/2);c=np.sqrt(-np.expm1(-lam*H)/lam)
  # Exact linear Gaussian convolution, stationary initial variance 1/lambda.
  # The nested coarse innovation is af*cf*z1+cf*z2; same reference at each coarse endpoint.
  Y=np.empty((4000,4,N),complex)
  for k in range(N):
   init=z[0,:,k]/np.sqrt(lam[k])
   innovations=c[k]*(a[k]*z[1::2,:,k]+z[2::2,:,k])
   Y[:,:,k]=lfilter([1.],[1.,-a[k]**2],innovations,axis=0,zi=(a[k]**2*init)[None,:])[0]
  Y=Y[first-1:]
  assert len(Y)==int(d['stat_count'])
  Ylow=Y[::4,:,d['low_indices']]
  scale=R**2;Ky=K[d['low_indices']]
  PY=scale*np.mean(abs(Y)**2,axis=0);EY=scale/lam
  low=d['low_modes']
  q=d['physical_scalar'][:,0,j,:,0];b=d['physical_scalar'][:,0,j,:,9];y=Y[:,:,i0].real/np.sqrt(R)
  anchor=b_at(m)/np.sqrt(R)
  res=[]
  for T in [1,2,4,8,16,24,32]:
   lag=round(T/(H*R**2))
   x=resp(q,b,y,anchor,m,R,H,lag,np.arange(4))
   # Leave-one results reuse all-chain sums: fixed linear estimator means,
   # covariance fdt leave-one not needed for this diagnostic.
   x['leave_one']={k:[float(np.mean(np.delete(v,i))) for i in range(4)] for k,v in x['chain'].items()}
   res.append(x)
  rows.append(dict(R=R,tau=float(tau),sha256=hashlib.sha256((p/'STATIC_DEVELOPMENT.npz').read_bytes()).hexdigest(),response=res))
print(json.dumps({'scope':'original coarse finite-split linear uniform-drift response score from archived q,b, existing Gaussian innovation control. No new field experiment, nonlinear integration, or time-arrow movie. Overlapping windows only, four chains, finite burn. Response and FDT time-even diagnostic remain separate.','rows':rows},indent=2))
