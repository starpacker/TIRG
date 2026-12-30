"""Descriptive same-data conditional drift and Fisher-debt test, no integrations."""
import sys,json
from pathlib import Path
import numpy as np
d=Path(sys.argv[1]);r=json.loads((d/'RECEIPT.json').read_text());R=int(r.get('size_R',4));V=R**3
Kcaps={4:{-.234:1.225,-.20:1.148,-.175:1.093,-.15625:1.053},5:{-.234:1.233,-.20:1.156,-.175:1.101,-.15625:1.061},6:{-.234:1.245,-.20:1.169,-.175:1.114,-.15625:1.074}}
z=np.load(d/'STATIC_DEVELOPMENT.npz');a=.18*np.sqrt(3)
def summarize(arr,t):
 q,A,G,C,*_,b,f,Lf=np.moveaxis(arr,-1,0);S=q.var();J=q*A/6+C/18;K=Kcaps[R][float(t)]
 Lam=t+np.mean(q*q+A)/6
 B0=Lam-1/(V*S)
 rows=[]
 for n in (8,16,32):
  ed=np.r_[-np.inf,np.quantile(q,np.arange(1,n)/n),np.inf]
  vd=vu=vj=cgj=0.
  for lo,hi in zip(ed[:-1],ed[1:]):
   m=(q>=lo)&(q<hi);w=m.mean()
   if not np.any(m):continue
   vd+=V*w*b[m].var();vu+=V*w*b[m].mean()**2
   vj+=V*w*J[m].var();cgj-=V*w*a*np.mean((G[m]-G[m].mean())*(J[m]-J[m].mean()))
  rows.append(dict(bins=n,D_bin_empirical=float(vd),u_bin_empirical=float(vu),Nshape_bin_empirical=float(vu-1/(V*S)),
                   VVarJ_bin_empirical=float(vj),negative_aVCovGJ_bin=float(cgj),
                   implied_remaining_score_empirical=float(B0-(vu-1/(V*S))-vj-cgj),
                   critical_D_floor_if_u_zero=float(Lam**2/K),D_over_critical_floor_if_u_zero=float(vd*K/Lam**2)))
 return dict(Lambda=float(Lam),score_bound=K,chi=float(V*S),critical_D_floor_if_u_zero=float(Lam**2/K),sample_V_Eb2=float(V*np.mean(b*b)),bins=rows)
rows=[]
for rate in range(2):
 for j,t in enumerate(z['taus']):
  arr=z['physical_scalar'][:,rate,j]
  rows.append(dict(R=R,rate=['coarse','fine'][rate],tau=float(t),all=summarize(arr,t),chains=[summarize(arr[:,c],t) for c in range(arr.shape[1])],first_half=summarize(arr[:len(arr)//2],t),second_half=summarize(arr[len(arr)//2:],t)))
(d/'CONDITIONAL_DRIFT_POSTHOC.json').write_text(json.dumps(dict(scope='development empirical binning only; population binning D is an upper bound for D, empirical binning is not a CI; u-bin is a population lower not upper; score remainder nominal only; no new integrations',rows=rows),indent=2))
