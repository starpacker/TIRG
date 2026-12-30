"""Read only already-authorized R4/R5 archive. No trajectories or confirmation."""
import json,numpy as np
from pathlib import Path
rows=[]
for R,n in [(4,'first_gate_R4_static_preflight_raw_20261230'),(5,'first_gate_R5_matched_raw_20261230')]:
 d=np.load(Path(n)/'STATIC_DEVELOPMENT.npz'); k2=np.sum(d['keys']**2,axis=1)
 A=d['full_square_sum'][1]/int(d['stat_count'])/R
 for it,t in enumerate(d['taus']):
  if t not in [-.234,-.15625]: continue
  for name,sel in [('outer_width1',k2>=(R-1)**2),('exact_outer',k2==R**2)]:
   val=A[it][:,sel].sum(1); density=int(sel.sum())/R**3
   rows.append(dict(R=R,tau=float(t),mask=name,modes=int(sel.sum()),density=density,mean_power=float(val.mean()),chain_min=float(val.min()),chain_max=float(val.max()),mean_power_per_density=float(val.mean()/density)))
print(json.dumps(rows,indent=2))
