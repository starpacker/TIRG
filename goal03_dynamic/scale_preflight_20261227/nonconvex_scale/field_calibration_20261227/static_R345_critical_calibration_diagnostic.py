"""Original authorized unordered static roots, no new acquisition.
Finite-step nominal normalized field mean and xi/L, no critical/RG certification."""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H
import numpy as np,json,hashlib
from pathlib import Path
P=Path(__file__).parent
def vstat(a,M):
 z=a[...,M.i0].real
 mu=z.mean();s0=((z-mu)**2).mean();s1=(abs(a[...,M.K==9])**2).mean()
 return np.array([mu,s0,s1,mu/np.sqrt(s0),np.sqrt(max(0.,s0/s1-1))/(2*np.pi)])
rows=[]
for R in (3,4,5):
 M=FieldStrang(R,*PARAM[R],H).model
 for seed in SEEDS[R]:
  f=P/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.load(open(P/f'R{R}_static_drift_{seed}_receipt.json'));assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['sha256'];d=np.load(f)['snapshots']
  for lev in (0,1):
   a=d[lev];p=vstat(a,M);j=np.array([vstat(np.delete(a,k,axis=1),M)for k in range(a.shape[1])]);se=np.sqrt((len(j)-1)*((j-j.mean(0))**2).mean(0));row=dict(R=R,seed=seed,level=['coarse','fine'][lev],raw_sha256=rec['sha256'],point=p.tolist(),chain_jackknife_SE=se.tolist());rows.append(row);print(R,seed,lev,p.tolist(),se.tolist())
(P/'STATIC_R345_CRITICAL_CALIBRATION_DIAGNOSTIC.json').write_text(json.dumps(dict(scope='existing authorized unordered active finite-step static full field; nominal raw physical mean and xi/L; not fixed point or effective scaling-field calibration certificate',columns=['mean X0','S0','S1','mean over sqrt S0','xi/L'],rows=rows),indent=2)+'\n')
