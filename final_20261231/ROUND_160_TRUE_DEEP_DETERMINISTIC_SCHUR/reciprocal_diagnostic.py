"""Static original development-only reciprocal weight diagnostic. No new trajectories or time-order inference."""
import json,hashlib,numpy as np
from pathlib import Path
from scipy.fft import irfftn,rfftn
paths={4:'first_gate_R4_static_preflight_raw_20261230',5:'first_gate_R5_matched_raw_20261230'}
s,kc,b,reserve=.1,.98,.02,.01
alpha=(1-4*s)/6; ds=9-.5832/s
rows=[]
for R,path in paths.items():
 p=Path(path)/'STATIC_DEVELOPMENT.npz'
 d=np.load(p);keys=d['keys'];lo=d['low_indices'];lk=keys[lo];zero=len(keys)//2
 lzero=np.flatnonzero(lo==zero)[0];pos=lk[:,2]>=0
 target=keys[np.sum(keys**2,axis=1)<(kc*R)**2];tpos=target[:,2]>=0;tw=np.where(target[tpos,2]==0,1,2)
 assert np.all(np.sum(lk**2,axis=1)<=R*R)
 for j,tau in enumerate(d['taus']):
  beta=-float(tau)
  if beta not in [.234,.15625]:continue
  A=(1-s)*((ds-b)*kc*kc-beta-reserve)
  lip=2*alpha*np.sqrt(A/(3*alpha))/(4*A/3)**2
  for lev in [0,1]:
   low=d['low_modes'][:,lev,j]
   raw=d['physical_scalar'][::4,lev,j]
   assert low.shape[:2]==raw.shape[:2]
   assert np.max(abs(low[:,:,lzero].real/np.sqrt(R)-raw[:,:,0]))<1e-10
   zlo=(abs(low)**2).sum(-1)/R
   zhi=raw[...,8]-zlo
   assert np.min(zhi)>=-1e-8
   out=[]
   for P in [32,48]:
    loc=tuple((lk[pos]%P)[:,i] for i in range(3))
    tt=tuple((target[tpos]%P)[:,i] for i in range(3))
    ff=low.reshape(-1,len(lk))/np.sqrt(R)
    powv=[];means=[]
    for m in range(0,len(ff),16):
     f=ff[m:m+16]
     aa=np.zeros((len(f),P,P,P//2+1),complex);aa[:,loc[0],loc[1],loc[2]]=f[:,pos]
     field=irfftn(aa,s=(P,)*3,axes=(-3,-2,-1))*P**3
     rec=1/(A+alpha*field**2)
     cc=rfftn(rec,axes=(-3,-2,-1))/P**3
     powv.extend(np.sum(abs(cc[:,tt[0],tt[1],tt[2]])**2*tw,axis=-1))
     means.extend(cc[:,0,0,0].real)
    power=np.array(powv).reshape(low.shape[:2]);mean=np.array(means).reshape(low.shape[:2])
    def one(idxs):
     v=power[:,idxs].mean()-mean[:,idxs].mean()**2
     err=lip*np.sqrt(np.maximum(0,zhi[:,idxs]).mean())
     return dict(truncated_projected_var=float(v),unknown_high_lipschitz_rms=float(err),triangle_lower=float(max(0,np.sqrt(max(v,0))-err)**2),triangle_upper=float((np.sqrt(max(v,0))+err)**2),truncated_mean=float(mean[:,idxs].mean()),high_power=float(zhi[:,idxs].mean()))
    out.append({'grid':P,'pooled':one(np.arange(4)),'leave_one':[one(np.arange(4)!=i) for i in range(4)]})
   z0=6*beta+1.04;h=A*alpha*z0*z0/(A*z0+alpha*12.5);t=1/(A+h)
   rows.append(dict(R=R,beta=beta,level=['coarse','fine'][lev],A=A,alpha=alpha,lip=lip,required_at_population_worst_moments=max(0,(beta-h)*t*t/A),results=out,source_sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
print(json.dumps({'scope':'retrospective original F=0 finite-burn partial full-field projection, FFT quadrature check only, unknown high error explicitly charged, NOT a population or critical gate','rows':rows},indent=2))
