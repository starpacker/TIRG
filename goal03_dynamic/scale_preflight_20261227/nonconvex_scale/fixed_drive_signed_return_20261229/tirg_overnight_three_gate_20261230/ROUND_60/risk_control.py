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
from numpy.polynomial import Polynomial as Poly
from math import comb
from scipy.special import factorial2
def normmom(c,v,n):
 if n==0:return 1.
 return sum(comb(n,k)*c**(n-k)*v**(k/2)*(1. if k==0 else factorial2(k-1)) for k in range(0,n+1,2))
GHx,GHw=np.polynomial.hermite.hermgauss(12)
def pmom_std(p):
    a=sum(x*normmom(0.,1.,n) for n,x in enumerate(p.coef))
    b=float(np.sum(GHw*p(np.sqrt(2)*GHx))/np.sqrt(np.pi))
    assert abs(a-b)<1e-10*(1+abs(b)), (a,b,p.coef)
    return a
def held(arr,y,anchor,var,Aref,Gref,EA,EG,VA,VG,CAG,R,tau,degree,held,method):
 q=arr[...,0]; A=arr[...,1];b=arr[...,9];V=R**3
 sel=np.arange(4)!=held
 m=q[:,sel].mean();scale=q[:,sel].std()
 M=np.vander((q[:,sel].ravel()-m)/scale,degree+1,increasing=True)
 if method=='drift':co=np.linalg.lstsq(M,b[:,sel].ravel(),rcond=None)[0]
 else:
  v=np.r_[0,M[:,:degree].mean(0)*np.arange(1,degree+1)/scale];co=np.linalg.solve(M.T@M/len(M)+1e-12*np.eye(degree+1),-v/V)
 p=Poly(co)
 def peval(x):return p((x-m)/scale)
 def pder(x):return p.deriv()((x-m)/scale)/scale
 # actual heldout records
 x=q[:,held];a=A[:,held];z=b[:,held]
 # Gaussian reference no C term; physical q' and independent A',G'.
 q0=anchor+y[:,held];A0=Aref[:,held];G0=Gref[:,held]
 alpha=.18*np.sqrt(3)
 bref=-tau*q0-q0**3/18-q0*A0/6+alpha*G0
 X=Poly([anchor,np.sqrt(var)]);meanb=-tau*X-X**3/18-EA*X/6+alpha*EG
 P=p((X-m)/scale);Pd=p.deriv()((X-m)/scale)/scale
 tail=normmom(anchor,var,2)*VA/36+alpha**2*VG-alpha*anchor*CAG/3
 exactB=pmom_std(meanb**2)+tail
 exactRisk=pmom_std((meanb-P)**2)+tail
 exactP2=pmom_std(P**2);exactPd=pmom_std(Pd)
 rawB=V*np.mean(z**2);cvB=rawB-V*(np.mean(bref**2)-exactB)
 rawRisk=V*np.mean((z-peval(x))**2);cvRisk=rawRisk-V*(np.mean((bref-peval(q0))**2)-exactRisk)
 rawP2=V*np.mean(peval(x)**2);cvP2=rawP2-V*(np.mean(peval(q0)**2)-exactP2)
 rawPd=np.mean(pder(x));cvPd=rawPd-np.mean(pder(q0))+exactPd
 rawL=tau+np.mean(x*x+a)/6
 cvL=rawL-(np.mean(q0*q0+A0)-(anchor**2+var+EA))/6
 def row(B,risk,P2,Pd,L):
  return dict(B=float(B),risk=float(risk),moment=float(B+P2+2*Pd),Lambda=float(L),U=float(2*L-2*B+risk),U_moment=float(2*L-B+P2+2*Pd),difference=float(B+P2+2*Pd-risk),Fisher_objective=float(-P2-2*Pd))
 return dict(held=held,method=method,degree=degree,coeff_standard=co.tolist(),raw=row(rawB,rawRisk,rawP2,rawPd,rawL),cv=row(cvB,cvRisk,cvP2,cvPd,cvL))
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
  y=Y[:,:,i0].real/np.sqrt(R);anchor=b_at(m)/np.sqrt(R);var=1/(R*m)
  non=K>0;Aref=np.sum(abs(Y[:,:,non])**2,axis=-1)/R
  Gref=np.sum(abs(Y[:,:,non])**2*K[non]/(9*R**2),axis=-1)/R
  vv=1/(R*lam[non]);ww=K[non]/(9*R**2)
  EA=float(vv.sum());EG=float((vv*ww).sum());VA=float(2*(vv**2).sum());VG=float(2*np.sum((vv*ww)**2));CAG=float(2*np.sum(vv**2*ww))
  for rate,rname in enumerate(['coarse','fine']):
   arr=d['physical_scalar'][:,rate,j]
   if rate==0:
    q=arr[...,0];beta=R**2*(-np.expm1(-m*H))/m
    err=float(np.max(abs(q[1:]-q[:-1]-beta*arr[:-1,:,9]-(y[1:]-a[i0]**2*y[:-1]))));assert err<1e-12
   else:err=None
   risk=[held(arr,y,anchor,var,Aref,Gref,EA,EG,VA,VG,CAG,R,tau,k,i,method) for method in ['drift','score'] for k in (1,3,5) for i in range(4)]
   rows.append(dict(R=R,tau=float(tau),rate=rname,sha256=hashlib.sha256((p/'STATIC_DEVELOPMENT.npz').read_bytes()).hexdigest(),replay_maxerr=err,risk=risk))
print(json.dumps({'scope':'exact reference Gaussian moments as held-chain independent training conditional controls, original b and full observable q,A actual static only; no physical integration, no new acquisition; finite burn not population CI','rows':rows},indent=2))
