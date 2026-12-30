"""Read a fully written atomic checkpoint without integration or continuation.
Produce an explicitly PARTIAL observational archive plus exact recovered state hash."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument('checkpoint_dir');p.add_argument('output_dir');a=p.parse_args()
src=Path(a.checkpoint_dir);dst=Path(a.output_dir)
if dst.exists():raise SystemExit('fresh output directory required')
cp=src/'CHECKPOINT.npz'
if not cp.exists():raise SystemExit('no durable checkpoint')
z=np.load(cp,allow_pickle=False);R=int(z['size_R']);V=R**3;seed=int(z['seed'])
assert R==6 and seed==202612301051
completed=int(z['completed_step_updates']);step=int(z['coarse_step']);count=int(z['stat_count'])
assert 0<=step<=4000 and step%250==0 and completed==24*step and completed<=96000
assert z['xc'].shape==z['xf'].shape
keys=np.array([(i,j,k)for i in range(-R,R+1)for j in range(-R,R+1)for k in range(-R,R+1)if i*i+j*j+k*k<=R*R],int);K=9*np.sum(keys**2,axis=1)
low=np.flatnonzero(K<=81)
assert z['xc'].shape==(2,4,len(K))
assert z['full_sum'].shape==(2,2,4,len(K))
assert z['full_square_sum'].shape==z['full_sum'].shape
assert count==max(0,step-1333)
if count:
 assert z['physical_scalar'].shape==(count,2,2,4,12)
 assert z['low_modes'].shape[0]==(count+3)//4
else: assert not z['physical_scalar'].size and not z['low_modes'].size
dst.mkdir()
raw=dst/'PARTIAL_STATIC_DEVELOPMENT.npz'
np.savez_compressed(raw,physical_scalar=z['physical_scalar'],low_modes=z['low_modes'],full_sum=z['full_sum'],full_square_sum=z['full_square_sum'],keys=keys,K=K,low_indices=low,taus=np.array([-.234,-.15625]),rs=R*R*np.array([-.234,-.15625]),stat_count=count)
def sha(p):
 with open(p,'rb') as f:
  return hashlib.file_digest(f,'sha256').hexdigest()
receipt=dict(scope='PARTIAL matched R6 observational checkpoint only; not a finalized physical run; no new integration or continuation',checkpoint_sha256=sha(cp),partial_raw_sha256=sha(raw),checkpoint_step=step,verified_completed_step_updates=completed,cap=96000,unobserved_tail_unknown=True,retained_samples=count,seed=seed,size_R=R,coarse_complete=False,physical_step_coarse=.048,physical_step_fine=.024)
(dst/'PARTIAL_RECEIPT.json').write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt,indent=2))
