"""Exact original coarse-step transition likelihood score from existing q,b data.
No propagation or h-trajectory. Finite-horizon response, not static susceptibility."""
import numpy as np,json,sys
from pathlib import Path
from scipy.optimize import brentq
d=Path(sys.argv[1]); rec=json.loads((d/'RECEIPT.json').read_text());R=int(rec.get('size_R',4));H=rec['step_coarse'];dt=R*R*H;V=R**3
z=np.load(d/'STATIC_DEVELOPMENT.npz');K=z['K'];u=R/3;g=.02*(R/3)**-.5
def split_m(tau):
 r=R*R*tau
 def b_at(m):
  v=np.sum(1/(m+K));src=g*np.sum(K/(m+K))
  return brentq(lambda b:r*b+u*(b**3+3*b*v)/6-src,0.,40.)
 return brentq(lambda m:m-r-u*(b_at(m)**2+np.sum(1/(m+K)))/2,.001,100.)
def response(q,b,tau):
 m=split_m(tau);B=R*R*(-np.expm1(-m*H))/m;v=(-np.expm1(-2*m*H))/m/R
 innovation=np.diff(q,axis=0)-B*b[:-1]
 standard=innovation/np.sqrt(v);score=B*innovation/v
 result=[]
 for T in [1,2,4,8,16,24,32]:
  k=int(round(T/dt));assert 0<k<len(q)
  S=np.concatenate([np.zeros((1,q.shape[1])),np.cumsum(score,axis=0)])
  sums=S[k:]-S[:-k]
  y=q[k:];marg=q.mean(axis=0);W=q-marg
  val=np.mean((y-marg)*sums,axis=0);chi=V*W.var(axis=0)
  C=np.mean(W[k:]*W[:-k],axis=0);fdt=V*(W.var(axis=0)-C)
  result.append(dict(T_actual=float(k*dt),response_by_chain=val.tolist(),response_mean=float(val.mean()),FDT_fluctuation_by_chain=fdt.tolist(),FDT_mean=float(fdt.mean()),chi_by_chain=chi.tolist(),score_sum_mean_by_chain=sums.mean(axis=0).tolist()))
 return dict(split_m_eng=float(m),physical_beta=float(B),noise_variance=float(v),
             innovation_std_mean_by_chain=standard.mean(axis=0).tolist(),innovation_std_variance_by_chain=standard.var(axis=0).tolist(),response=result)
rows=[]
for i,t in enumerate(z['taus']):
 arr=z['physical_scalar'][:,0,i];q=arr[...,0];b=arr[...,9]
 rows.append(dict(R=R,tau=float(t),coarse=True,**response(q,b,t)))
(d/'FIELD_RESPONSE_POSTHOC.json').write_text(json.dumps(dict(scope='exact coarse-step transition derivative with respect to infinitesimal physical uniform drift h; existing finite-burn trajectories only, no new integration, not static susceptibility nor response to separately calibrated field. Overlapping windows descriptive; independent chains only.',rows=rows),indent=2))
