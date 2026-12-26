"""Residual polynomial parity split before tangent lift; development feasibility."""
import time,json
from pathlib import Path
import numpy as np
from pilot_forward import realnoise,dot,obs,hidden
from ou_cubic_lift import split,scoregrad
from second_poly import polynomial
here=Path(__file__).resolve().parent
def rem(seed,xi,dt):
 S,v0,V=split(seed,xi,dt);_,g0,g=scoregrad(seed,xi,dt)
 R=dot(g0,v0)+np.sum(dot(g,V),axis=0)
 F=polynomial(seed,xi,dt,False)
 return F-.5*(S*S-R)
def run(seed,n=256,dt=.0005):
 rng=np.random.default_rng(seed);steps=round(.016/dt);vals=[];begin=time.time()
 for i in range(0,n,32):
  b=min(n-i,32);x=realnoise(rng,b);z=np.array([realnoise(rng,b)for j in range(steps)])
  px=x.copy();px[:,hidden]=0;pz=z.copy();pz[:,:,hidden]=0
  a=rem(x,z,dt);n0=rem(2*px-x,2*pz-z,dt)
  vals.append(np.column_stack([a,.5*(a-n0),.5*(a+n0)]))
 v=np.concatenate(vals)
 ret=dict(seed=seed,n=n,scope='exact polynomial parity projection on Gaussian source; not actual conditional residual',total=float(np.mean(v[:,0]**2)),odd=float(np.mean(v[:,1]**2)),even=float(np.mean(v[:,2]**2)),odd_fraction=float(np.mean(v[:,1]**2)/(np.mean(v[:,1]**2)+np.mean(v[:,2]**2))),seconds=time.time()-begin)
 print(ret,flush=True);return ret
if __name__=='__main__':
 out=[run(202612270312),run(202612270313)]
 (here/'rem_parity.json').write_text(json.dumps(out,indent=2)+'\n')
