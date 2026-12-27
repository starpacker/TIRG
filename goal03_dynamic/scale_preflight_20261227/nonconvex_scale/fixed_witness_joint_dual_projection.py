"""Contract the complete M0+M1 joint error ledger onto prior frozen scalar witness.
No new target selection or camera changes; physical M-M0-M1 unpriced."""
from fixed_witness_duhamel import Duhamel,RefChain
from quartic_camera_stationarity_basis import canon
from quartic_joint_first_error_operator import *
def run24():
   t=time.time();B=Basis();idx={tuple((tuple(k),i)for k,i in x):j for j,x in enumerate(B.orbits)}
   W0=Duhamel(RefChain(.001));v=np.zeros(427);rawtime=[]
   for ix,pairs,patterns in W0.noise_terms:
      W=[tuple(M.keys[i])for i in ix]
      for times,w,fc,const in patterns:
         k,s=canon(W,times)
         if s:v[idx[k]]+=w*s
         rawtime.append((W,list(map(int,times)),float(w)))
   A=np.load(here/'quartic_joint_dual_covariance.npz')['A'];L=np.load(here/'quartic_joint_dual_covariance.npz')['whitening'];Z=np.load(here/'quartic_dual_galerkin_correction.npz');Z1=np.load(here/'quartic_M1_dual_projection.npz')
   # Z1 residual is whitened metric Gram. v = L d, map to direction d.
   d=np.linalg.solve(L,v);a=A@v
   raw0=float(np.sqrt(max(0,a@Z['gram']@a)));raw1=float(np.sqrt(max(0,d@Z1['residual']@d)))
   op0=.508*np.sqrt(3.116814)*raw0;op1=.508*np.sqrt(3.116814)*raw1
   old=np.load(here/'quartic_dual_source_replay_202612270655.npz')['combined']@d
   # M1 correction source from previous same basis, use separate evaluation later.
   M1v=Z1['coef']@v;M0v=Z['coef']@a
   out=dict(scope='prior fixed scalar witness projected joint response ledger; reference numerical residual, not true sign',nonzero_weights=int(np.count_nonzero(v)),max_weight=float(np.max(abs(v))),whitened_direction_norm=float(np.linalg.norm(d)),M0_residual_Gaussian_RMS=raw0,M1_residual_Gaussian_RMS=raw1,M0_fee_numeric=op0,M1_fee_numeric=op1,combined_fee_numeric=op0+op1,M0_source_mean=float(old.mean()),M0_source_SE=float(old.std(ddof=1)/np.sqrt(len(old))),M1_dual_coef_norm=float(np.linalg.norm(M1v)),elapsed=time.time()-t)
   (here/'fixed_witness_joint_dual_projection.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(here/'fixed_witness_joint_dual_projection.npz',v=v,d=d,M0v=M0v,M1v=M1v);print(out,flush=True)
if __name__=='__main__':run24()
