"""Replay polynomial upper conservatively from archived shift norms alone.
Exact e·v unavailable; maximize over its Cauchy range (convex quadratic)."""
import numpy as np,json
from pathlib import Path
d=np.load(Path(__file__).with_name('reversal_anchor_202612270606.npz'))['rows'];base,same,mix,e2,R2,A,V=np.moveaxis(d,-1,0);B=np.maximum(0,2*same-e2)
ups=[]
for w in [B,np.maximum(0,2*(A+V)-B)]:
 C=(V-A-w)/2;tmax=e2*V
 P0=.5*(e2-C*C)+.5*(w*(A*A+A)+C*C*(A*A+5*A+2))+(C**3*(A+3)+3*C*w*(A+1))/3+(C**4+6*C*C*w+3*w*w)/12
 coef=-.5+.5*(A*A+A)+C*(A+1)+.5*(C*C+w)
 poly=np.maximum(P0,P0+coef*tmax+tmax*tmax/12)
 ups.append(np.minimum(np.maximum(poly,0),.5*(e2+w)))
pv=np.minimum(*ups);best=np.minimum(base,pv)
out=dict(scope='retrospective polynomial upper using conservative Cauchy bound on e·v; finite numerical diagnostic not actual continuum KL',prior_mean=float(base.mean()),polynomial_mean=float(pv.mean()),combined_mean=float(best.mean()),quantiles=np.quantile(best,[0,.05,.5,.95,1]).tolist())
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
