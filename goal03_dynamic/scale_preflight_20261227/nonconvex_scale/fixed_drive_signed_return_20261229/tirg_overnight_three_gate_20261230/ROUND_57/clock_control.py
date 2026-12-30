"""Algebraic time-even Gaussian covariance control of already acquired static records; no physical integration.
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
def qcov(q,y,anchor,var,ar,lag,cv):
    qm=q[:len(q)-lag]-anchor;qp=q[lag:]-anchor
    ym=y[:len(y)-lag];yp=y[lag:]
    A=qm.mean(0);B=qp.mean(0);C=(qm*qp).mean(0)
    if cv:
        A-=ym.mean(0);B-=yp.mean(0);C-=(ym*yp).mean(0)-var*ar**lag
    n=len(A)
    return C.mean()-(A.sum()*B.sum()-(A*B).sum())/(n*(n-1))
def modecov(q,y,var,ar,lag,cv):
    c=np.mean((q[:len(q)-lag]*q[lag:].conj()).real)
    if cv:c-=np.mean((y[:len(y)-lag]*y[lag:].conj()).real)-np.mean(var*ar**lag)
    return c
def clock(values,dt):
    vals=np.asarray(values)/values[0]
    def crossing(level):
        hit=np.flatnonzero(vals<=level)
        if len(hit)==0:return None
        i=hit[0]
        return float(dt*(i-1+(vals[i-1]-level)/(vals[i-1]-vals[i]))) if i else 0.
    ints={}
    for t in (2,4,8,16):
        n=min(len(vals)-1,round(t/dt))
        ints[str(t)]=float(dt*np.trapezoid(vals[:n+1]))
    return dict(var=float(values[0]),half=crossing(.5),efold=crossing(np.exp(-1)),integrals=ints,
      acf={str(t):float(vals[min(len(vals)-1,round(t/dt))]) for t in (.5,1,2,4,8,16)},covariance=[float(x) for x in values])
def compute(q,y,anchor,var,ar,x,uu,mode_var,mode_ar,dt):
    T=16
    vals={}
    for cv in (False,True):
        name="cv" if cv else "raw"
        vals[name]={'q':clock([qcov(q,y,anchor,var,ar,k,cv) for k in range(round(T/dt)+1)],dt),
        'shell':clock([modecov(x,uu,mode_var,mode_ar,k,cv) for k in range(round(T/(4*dt))+1)],4*dt)}
    return vals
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
   q=d['physical_scalar'][:,rate,j,:,0]; y=Y[:,:,i0].real/np.sqrt(R)
   anchor=b_at(m)/np.sqrt(R);var=1/(R*m)
   ix=Ky==9
   x=low[:,rate,j][:,:,ix]/np.sqrt(R);uu=Ylow[:,:,ix]/np.sqrt(R)
   mode_var=1/(R*lam[d['low_indices'][ix]]);mode_ar=a[d['low_indices'][ix]]**8
   dt=H*R**2
   if rate==0:
    bet=R**2*(-np.expm1(-m*H))/m
    b=d['physical_scalar'][:-1,0,j,:,9]
    residual=q[1:]-q[:-1]-bet*b
    noise=y[1:]-(a[i0]**2)*y[:-1]
    maxerr=np.max(abs(residual-noise));assert maxerr<1e-12
   else:maxerr=None
   res=compute(q,y,anchor,var,a[i0]**2,x,uu,mode_var,mode_ar,dt)
   # Independent observable check: predict shell autocorrelation from q variance and bare K,
   # not from shell dynamics or its measured variance. Same archived dataset, not blind validation.
   for name in ('raw','cv'):
    qchi=R**3*res[name]['q']['var']
    for key,dtk in [('q',dt),('shell',4*dt)]:
     C=np.asarray(res[name][key]['covariance']);T=np.arange(len(C))*dtk
     use=T<=4
     rate_pred=1/qchi+(9/R**2 if key=='shell' else 0)
     res[name][key]['q_based_pred_efold']=float(1/rate_pred)
     res[name][key]['q_based_pred_maxacf_error_T4']=float(np.max(np.abs(C[use]/C[0]-np.exp(-rate_pred*T[use]))))
   lo=[]
   for omit in range(4):
    idx=np.delete(np.arange(4),omit)
    lo.append(compute(q[:,idx],y[:,idx],anchor,var,a[i0]**2,x[:,idx],uu[:,idx],mode_var,mode_ar,dt))
   rows.append(dict(R=R,tau=float(tau),rate=rname,sha256=hashlib.sha256((p/'STATIC_DEVELOPMENT.npz').read_bytes()).hexdigest(),coarse_noise_replay_maxerr=None if maxerr is None else float(maxerr),physical_dt=dt,results=res,leave_one=lo))
print(json.dumps({'scope':'same authorized STATIC records time-even autocovariance; analytic existing innovation control; no time-arrow movies, no real integration or new trials. Finite burn, no stationary CI or critical exponent inference. Short lag q cross-chain anchored moment target as in R56.', 'rows':rows},indent=2))
