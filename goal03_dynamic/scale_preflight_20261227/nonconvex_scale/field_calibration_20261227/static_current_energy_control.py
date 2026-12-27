"""Same frozen static snapshots: exact stationary current-energy identity diagnostic.
E||v||² = E[b·w + D div w], w=-g K P X².
No new paths; finite sample can yield negative estimates (retain).
"""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,drift
import numpy as np,json,hashlib
from pathlib import Path
HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model
 allrows=[]
 for seed in SEEDS[R]:
  p=HERE/f"R{R}_static_drift_{seed}_snapshots.npz";rec=json.loads((HERE/f"R{R}_static_drift_{seed}_receipt.json").read_text());assert rec["sha256"]==sha(p)
  a=np.load(p)["snapshots"];lev=[]
  for l in range(2):
   chains=[]
   for c in range(N):
    vals=[]
    for j in range(0,a.shape[1],8):
     X=a[l,j:j+8,c,:];b=drift(M,X);w=-M.g*M.K*M.modes(M.field(X)**2)
     div=-2*M.g*np.sum(M.K)*X[:,M.i0].real
     dot=np.sum((b.conj()*w).real,axis=1);en=np.sum(abs(w)**2,axis=1)
     vals.append(np.stack([en,dot,div,dot+div],axis=1))
    chains.append(np.concatenate(vals).mean(0))
   lev.append(chains)
  allrows.append(lev)
 x=np.array(allrows);point=x.mean((0,2))
 jc=x.transpose(1,0,2,3).reshape(2,-1,4)
 se=jc.std(1,ddof=1)/np.sqrt(jc.shape[1])
 hodge=json.loads((HERE/f"R{R}_static_active_hodge_projection.json").read_text())
 resid=np.asarray(hodge["projection_stage_stats"])[:,:,2] # lev, held root
 # accurate records per held root actual empirical J, no bias certification
 perroot=x.mean(2).transpose(1,0,2);diff=resid-perroot[:,:,3]
 out=dict(scope="same frozen static snapshots only, finite-step estimates not true invariant certificate",R=R,
   columns=["w_energy","b_dot_w","div_w","true_current_energy_plugin"],point=point.tolist(),chain_SE=se.tolist(),
   per_root=perroot.tolist(),crossfit_w_projection_residual_energy=resid.tolist(),
   projection_missing_gradient_energy_plugin=diff.tolist(),raw_chain=x.tolist())
 (HERE/f"R{R}_static_current_energy_control.json").write_text(json.dumps(out,indent=2)+"\n")
 print(R,"fine true energy",point[1,3],"SE",se[1,3],"approx_residual",resid[1].tolist(),"gap",diff[1].tolist(),flush=True)
if __name__=="__main__":
 for R in PARAM:run(R)

