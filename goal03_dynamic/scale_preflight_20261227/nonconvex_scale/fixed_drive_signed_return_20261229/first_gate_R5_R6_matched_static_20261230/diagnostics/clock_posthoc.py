"""Same authorized static archive, independent fixed physical autocorrelation windows.
Descriptive finite burn only. No time-arrow or new acquisition."""
import numpy as np,json,sys
from pathlib import Path
d=Path(sys.argv[1]); receipt=json.loads((d/'RECEIPT.json').read_text());R=int(receipt.get('size_R',4));V=R**3;dt=R**2*receipt['step_coarse'];z=np.load(d/'STATIC_DEVELOPMENT.npz');x=z['physical_scalar'];low=z['low_modes'];K=z['K'][z['low_indices']]
def ac(x,dt,pooled):
 # first axis time, second independent chain, possible mode axis
 m=np.mean(x,axis=0,keepdims=True) if not pooled else np.mean(x,axis=(0,1),keepdims=True)
 x=x-m;var=np.mean(abs(x)**2)
 N=min(len(x)-1,int(round(16/dt)))
 vals=np.array([np.mean((x[k:]*x[:-k].conj()).real)/var if k else 1. for k in range(N+1)])
 at={str(t):float(vals[min(N,round(t/dt))]) for t in [0.5,1,2,4,8,16]}
 ints={str(t):float(dt*np.trapezoid(vals[:min(N,round(t/dt))+1])) for t in [2,4,8,16]}
 below=np.flatnonzero(vals<=np.exp(-1)); efold=float(below[0]*dt) if len(below) else None
 # no clipping or selecting window by observed outcome
 return dict(variance=float(var),acf=at,integrated_cutoffs_s=ints,first_e_fold_s=efold)
rows=[]
for rate in range(2):
 for j,t in enumerate(z['taus']):
  q=x[:,rate,j,:,0]; shell=low[:,rate,j][:,:,K==9]
  # individual real-conjugate modes retained; complex temporal covariance real part
  rows.append(dict(R=R,rate=['coarse','fine'][rate],tau=float(t),q_pooled=ac(q,dt,True),q_within_chain=ac(q,dt,False),
    q_individual=[ac(q[:,c:c+1],dt,False) for c in range(q.shape[1])],
    first_shell_pooled=ac(shell/np.sqrt(R),4*dt,True),first_shell_within_chain=ac(shell/np.sqrt(R),4*dt,False)))
(d/'CLOCK_POSTHOC.json').write_text(json.dumps(dict(scope='fixed-window nominal ACF of preflight only, no stationarity/continuum or dynamic exponent inference; s=R²t_engineering',rows=rows),indent=2))
