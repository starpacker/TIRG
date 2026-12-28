"""Approved old unordered full-state snapshots only, exact Fourier polynomial integrals.
No time order, no new physical acquisitions."""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H
from pathlib import Path
from scipy.fft import fftn,ifftn,next_fast_len
import numpy as np,json,hashlib
P=Path(__file__).parent;m=6547816333015511/2251799813685248
def calc(M,X):
 R=M.R;G=next_fast_len(6*R+1);idx=tuple((M.keys%G).T)
 mat=np.zeros((len(X),G,G,G),complex);mat[:,idx[0],idx[1],idx[2]]=X
 f=ifftn(mat,axes=(-3,-2,-1))*G**3;assert abs(f.imag).max()<1e-10
 f=f.real;f2=f*f;f3=f*f2
 z=(abs(X)**2).sum(1);Q=(f2*f2).mean((-3,-2,-1));six=(f3*f3).mean((-3,-2,-1))
 pc=fftn(f3,axes=(-3,-2,-1))/G**3;pc=pc[:,idx[0],idx[1],idx[2]]
 pr=(abs(pc)**2).sum(1)
 # independent actual native grid retained cubic; no trajectory
 n=M.modes(M.field(X)**3);assert abs(n-pc).max()<1e-9
 assert np.min(six-pr)>-1e-9
 vals=np.stack([z/R,Q/R**2,six/R**3,pr/R**3,Q**1.5/R**3,six/np.maximum(pr,1e-30),Q*Q/np.maximum(z*pr,1e-30)],axis=-1)
 return vals
def main():
 rows=[]
 for R in (3,4,5):
  M=FieldStrang(R,*PARAM[R],H).model
  for seed in SEEDS[R]:
   f=P/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.load(open(P/f'R{R}_static_drift_{seed}_receipt.json'));assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['sha256'];d=np.load(f)['snapshots']
   for lev in (0,1):
    X=d[lev];flat=X.reshape(-1,M.N);part=[]
    for i in range(0,len(flat),12):part.append(calc(M,flat[i:i+12]))
    a=np.concatenate(part).reshape(X.shape[:2]+(7,));v=a.mean((0,1));m0=a.mean(0);se=m0.std(0,ddof=1)/np.sqrt(len(m0))
    row=dict(R=R,seed=seed,level=['coarse','fine'][lev],raw_sha256=rec['sha256'],point=v.tolist(),chain_SE=se.tolist(),record_max=a.max((0,1)).tolist());rows.append(row);print(R,seed,lev,v.tolist(),flush=True)
  (P/'STATIC_ACTUAL_SIXTH_MOMENT_DIAGNOSTIC.json').write_text(json.dumps(dict(scope='old approved unordered true finite-step field snapshots, exact degree6 Fourier quadrature, nominal finite R diagnostic only; no uniform population moment proof',columns=['Z/R','Q/R²','full φ⁶/R³','projected cubic L2²/R³','Q^1.5/R³','full sixth/projected cubic squared','Q²/(Z projected cubic squared)'],rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
