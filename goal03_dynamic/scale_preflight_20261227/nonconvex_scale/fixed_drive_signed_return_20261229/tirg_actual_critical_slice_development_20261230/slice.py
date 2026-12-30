"""Pure posthoc of complete prior R4/R5 development receipts; no integration.
Fixed three unit-width standardized-q slices; report all including unselected mass points."""
import numpy as np,json
from pathlib import Path
out=[]
for R,n in [(4,'first_gate_R4_static_preflight_raw_20261230'),(5,'first_gate_R5_matched_raw_20261230')]:
 d=np.load(Path(n)/'STATIC_DEVELOPMENT.npz');y=d['physical_scalar'][:,1]
 for it,tau in enumerate(d['taus']):
  q=y[:,it,:,0];b=y[:,it,:,9]
  mu=q.mean();sd=q.std();z=(q-mu)/sd
  residual=np.zeros_like(b)
  for j in range(q.shape[1]):
   keep=np.arange(q.shape[1])!=j;zz=z[:,keep].ravel();bb=b[:,keep].ravel()
   coeff=np.linalg.lstsq(np.column_stack([np.ones_like(zz),zz,zz**2,zz**3]),bb,rcond=None)[0]
   residual[:,j]=b[:,j]-np.polynomial.polynomial.polyval(z[:,j],coeff)
  for a,c in [(-1.5,-.5),(-.5,.5),(.5,1.5)]:
   zmask=(z>=a)&(z<c);vals=[]
   for j in range(q.shape[1]):
    mask=zmask[:,j]
    vals.append(float(R**3*np.mean(residual[mask,j]**2)) if mask.any() else None)
   out.append(dict(R=R,tau=float(tau),slice=[a,c],mass=float(zmask.mean()),nominal_error=float(R**3*np.mean(residual[zmask]**2)),chain_errors=vals))
print(json.dumps(out,indent=2))
