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
def gfit(P,K,R,ns=3):
    ks=np.unique(K[K!=0])[:ns]; x=ks/R**2
    y=np.array([1/P[K==k].mean() for k in ks])
    a,b=np.linalg.lstsq(np.stack([np.ones(ns),x],axis=1),y,rcond=None)[0]
    return dict(intercept=float(a),slope=float(b),P1=float(P[K==9].mean()))
def qstats(q, y, anchor, var, R, useCV):
    # q: physical samples from four independent chains.  y: known centered stationary
    # auxiliary Gaussian (same raw innovations); zero mean, variance var at every time.
    q0=q-anchor
    m=q0.mean(0); S=(q0**2).mean(0)
    if useCV: m=m-y.mean(0); S=S-(y**2).mean(0)+var
    n=len(m)
    ch=R**3*(S.mean()-((m.sum()**2-(m**2).sum())/(n*(n-1))))
    return dict(q_mean=float(anchor+m.mean()),chi_cross=float(ch),Gamma0_cross=float(1/ch),chain_m=m.tolist(),chain_S=S.tolist())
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
  for rate,rname in enumerate(['coarse','fine']):
   Px=scale*d['full_square_sum'][rate,j]/len(Y)
   Pcv=Px-PY+EY[None,:]
   raw=Px.mean(0);cv=Pcv.mean(0)
   q=d['physical_scalar'][:,rate,j,:,0];y=Y[:,:,i0].real/np.sqrt(R);anchor=b_at(m)/np.sqrt(R);var=1/(R*m)
   q_raw=qstats(q,y,anchor,var,R,False);q_cv=qstats(q,y,anchor,var,R,True)
   # Check controlled vs raw finite-chain dispersion for each shell. These are descriptive,
   # and not CIs from correlated samples. Shell CV coefficient fixed at 1 (no optimization).
   shell=[]
   for k in np.unique(K[K>0])[:6]:
    raw_vec=Px[:,K==k].mean(1);cv_vec=Pcv[:,K==k].mean(1)
    shell.append(dict(k2=int(k//9),raw=float(raw_vec.mean()),cv=float(cv_vec.mean()),
      raw_sd=float(raw_vec.std(ddof=1)),cv_sd=float(cv_vec.std(ddof=1)),
      corr=float(np.corrcoef(Px[:,K==k].mean(1),PY[:,K==k].mean(1))[0,1])))
   hs=[]
   for ind in np.array_split(np.arange(len(Ylow)),2):
    yy=Ylow[ind];x=low[ind,rate,j,:,:]
    Xsq=scale*np.mean(abs(x)**2,axis=(0,1));Ysq=scale*np.mean(abs(yy)**2,axis=(0,1));cvh=Xsq-Ysq+EY[d['low_indices']]
    qh=qstats(q[::4][ind],y[::4][ind],anchor,var,R,False);qhc=qstats(q[::4][ind],y[::4][ind],anchor,var,R,True)
    hs.append(dict(raw_fit=gfit(Xsq,Ky,R),cv_fit=gfit(cvh,Ky,R),raw_q=qh,cv_q=qhc))
   # innovative correlation check: q exact coarse recurrence gives realized innovation; compare reconstructed seed.
   if rate==0:
    bet=R**2*(-np.expm1(-m*H))/m
    b=d['physical_scalar'][:-1,0,j,:,9]
    residual=q[1:]-q[:-1]-bet*b
    noise=(Y[1:,:,i0].real-(a[i0]**2)*Y[:-1,:,i0].real)/np.sqrt(R)
    maxerr=np.max(abs(residual-noise))
    assert maxerr<1e-12,(R,tau,maxerr)
   else:maxerr=None
   rows.append(dict(R=R,tau=float(tau),rate=rname,hartree_m=float(m),hartree_anchor=float(anchor),
     sha256=hashlib.sha256((p/'STATIC_DEVELOPMENT.npz').read_bytes()).hexdigest(),coarse_noise_replay_maxerr=None if maxerr is None else float(maxerr),
     q_raw=q_raw,q_cv=q_cv,raw_fit=gfit(raw,K,R),cv_fit=gfit(cv,K,R),
     shell=shell,halves=hs,leave_one=[dict(raw_fit=gfit(np.delete(Px,k,axis=0).mean(0),K,R),
      cv_fit=gfit(np.delete(Pcv,k,axis=0).mean(0),K,R),raw_q=qstats(np.delete(q,k,axis=1),np.delete(y,k,axis=1),anchor,var,R,False),cv_q=qstats(np.delete(q,k,axis=1),np.delete(y,k,axis=1),anchor,var,R,True)) for k in range(4)]))
print(json.dumps({'scope':'archive-only analytic Gaussian linear convolution control with known expectations, no new physical samples; finite burn, four chain descriptive estimates; nonzero translation symmetry; q cross-chain common mean caveat','rows':rows},indent=2))
