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
def cross(a,b):
    n=len(a)
    return (a.sum()*b.sum()-(a*b).sum())/(n*(n-1))
def ledger(arr,y,anchor,var,Aref,Gref,EA,EG,R,tau,cv):
    q,A,G,C,*_=np.moveaxis(arr,-1,0);x=q-anchor;qr=anchor+y
    # F: q, q^3, A, qA, G, C.  Reference only first five (no artificial cubic field).
    F=np.stack([q,q**3,A,q*A,G,C,q**2],axis=-1)
    F0=np.stack([qr,qr**3,Aref,qr*Aref,Gref,np.zeros_like(qr),qr**2],axis=-1)
    ef=np.array([anchor,anchor**3+3*anchor*var,EA,anchor*EA,EG,0.,anchor**2+var])
    eyf=np.array([var,3*anchor**2*var+3*var**2,0.,var*EA,0.,0.,2*anchor*var])
    xm=x.mean(0);fm=F.mean(0);xf=(x[...,None]*F).mean(0)
    if cv:
        xm-=y.mean(0);fm-=F0.mean(0)-ef;xf-=(y[...,None]*F0).mean(0)-eyf
    cov=xf.mean(0)-np.array([cross(xm,fm[:,j]) for j in range(F.shape[-1])])
    s=cov[0]
    ell=tau+fm[:,2].mean()/6+cov[1]/(18*s)
    BG=.18*np.sqrt(3)*cov[4]/s;BC=-cov[5]/(18*s);BA=-cov[3]/(6*s)+fm[:,2].mean()/6
    B=BA+BG+BC;net=ell-B
    cfb=-tau*cov[0]-cov[1]/18-cov[3]/6-cov[5]/18+.18*np.sqrt(3)*cov[4]
    assert abs(net+cfb/s)<1e-12
    return dict(chi_cross=float(R**3*s),qmean=float(anchor+xm.mean()),ell=float(ell),B_A=float(BA),B_G=float(BG),B_C=float(BC),B0=float(B),net_restoring=float(net),loop_gain=float(B/ell),
      mean_G=float(fm[:,4].mean()), active_mean_source=float(.18*np.sqrt(3)*fm[:,4].mean()), mean_A=float(fm[:,2].mean()), mean_q=float(fm[:,0].mean()), curvature_coefficient=float(-R**3*(cov[2]+cov[6])/6), q_cov_b_timesV=float(R**3*cfb),residual=float(net-1/(R**3*s)))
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
  y=Y[:,:,i0].real/np.sqrt(R);anchor=b_at(m)/np.sqrt(R);var=1/(R*m)
  non=K>0;Aref=np.sum(abs(Y[:,:,non])**2,axis=-1)/R
  Gref=np.sum(abs(Y[:,:,non])**2*K[non]/(9*R**2),axis=-1)/R
  EA=float(np.sum(1/lam[non])/R);EG=float(np.sum(K[non]/lam[non]/(9*R**2))/R)
  for rate,rname in enumerate(['coarse','fine']):
   arr=d['physical_scalar'][:,rate,j]
   if rate==0:
    q=arr[...,0];bet=R**2*(-np.expm1(-m*H))/m
    err=float(np.max(abs(q[1:]-q[:-1]-bet*arr[:-1,:,9]-(y[1:]-a[i0]**2*y[:-1]))));assert err<1e-12
   else:err=None
   results={name:ledger(arr,y,anchor,var,Aref,Gref,EA,EG,R,tau,cv) for name,cv in [('raw',False),('cv',True)]}
   loo=[]
   for omit in range(4):
    idx=np.delete(np.arange(4),omit)
    loo.append({name:ledger(arr[:,idx],y[:,idx],anchor,var,Aref[:,idx],Gref[:,idx],EA,EG,R,tau,cv) for name,cv in [('raw',False),('cv',True)]})
   rows.append(dict(R=R,tau=float(tau),rate=rname,sha256=hashlib.sha256((p/'STATIC_DEVELOPMENT.npz').read_bytes()).hexdigest(),coarse_noise_replay_maxerr=err,results=results,leave_one=loo))
print(json.dumps({'scope':'same authorized finite-burn static records, added q² for nominal true continuous stationary short-time field-variance response coefficient -V Cov(q,q²+A)/6; exact archived Gaussian controls, not actual stationary or continuum certificate.','rows':rows},indent=2))
