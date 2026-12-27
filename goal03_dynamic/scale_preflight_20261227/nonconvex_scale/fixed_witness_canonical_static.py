"""Canonical fixed witness static control with actual passive Gibbs starts.
Reference and trial residuals unpriced; no new active movie data."""
from fixed_witness_stationary_cancel_stein import *
from fixed_witness_canonical import CanonicalDuhamel
import os
def run29(seed=202612270665,n=128):
    import time
    t=time.time();W=CanonicalDuhamel(RefChain(.001));P=buildnew(W);print('canonical static polys',{k:len(v)for k,v in P.items()if isinstance(v,dict)},flush=True)
    rng=np.random.default_rng(seed);X,p=sample(rng,n);of=json.loads((here/'fixed_witness_static_stein.json').read_text())['independent_center_offset'];rows=[]
    for j,x in enumerate(np.array_split(X,(n+31)//32)):
        rows.append(direct_new(x,P,of));print('batch',j+1,time.time()-t,flush=True)
    A=np.concatenate(rows);names=['radial','h_M','u2','k_residual','new_total','new_radial_stein']
    out=dict(scope='canonical fixed witness static exact control on fresh physical passive Gibbs; dynamic and other residuals unpriced',seed=seed,n=n,proposals=p,terms=[dict(name=name,mean=float(v.mean()),SE=float(sd(v)/np.sqrt(n)),RMS=float(np.mean(v*v)**.5))for name,v in zip(names,A.T)],elapsed=time.time()-t)
    (here/'fixed_witness_canonical_static.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/f'fixed_witness_canonical_static_{seed}.npz',rows=A);print(out,flush=True)
if __name__=='__main__':run29(n=int(os.environ.get('TIRG_N',128)))
