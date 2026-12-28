"""Static same-budget p-proxy on already-authorized unordered active snapshots.
No time ordering, new acquisition, confirmation or acceptance threshold.
Exploratory sample moments only; root/chain and step differences retained."""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,CAM,NOISE
from pathlib import Path
import numpy as np,hashlib,json
P=Path(__file__).parent
out=[]
for R in (3,4,5):
 M=FieldStrang(R,*PARAM[R],H).model;ids=[M.idx[p]for p in CAM['B']];noise=np.array([NOISE[int(M.K[k])] for k in ids]);rows=[]
 for seed in SEEDS[R]:
  f=P/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.load(open(P/f'R{R}_static_drift_{seed}_receipt.json'))
  assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['sha256']
  z=np.load(f)['snapshots'][...,ids]
  # Only equal-time permutation-invariant sums; never correlate records over time.
  abc=z[...,0].conj()*z[...,1]*z[...,2]
  power=abs(z)**2
  for lev in range(2):
   def stat(sel):
    m=abc[lev,:,sel].mean();p=power[lev,:,sel,:].mean(axis=(0,1));S=np.sqrt(np.prod(p+noise))
    return np.array([m.real,m.imag,m.real/S,m.imag/S,*p])
   ii=np.arange(z.shape[2]);x=stat(ii);jack=np.stack([stat(ii[ii!=k])for k in ii]);se=np.sqrt((len(ii)-1)*np.mean((jack-jack.mean(axis=0))**2,axis=0))
   rows.append(dict(R=R,seed=seed,level=['coarse','.002 fine'][lev],n_chains=len(ii),n_records_per_chain=z.shape[1],point=x.tolist(),chain_jackknife_SE=se.tolist(),raw_sha256=rec['sha256'],noise_complex_variance=noise.tolist()))
 print(R,[(a['seed'],a['level'],a['point'][2],a['chain_jackknife_SE'][2])for a in rows],flush=True);out.extend(rows)
(P/'STATIC_B_ENERGY_MIX_PROXY.json').write_text(json.dumps(dict(scope='same original B equal-time standardized triad third moment diagnostic, pre-existing authorized unordered active samples, no certified population or exponent',columns=['raw real','raw imaginary','normalized real','normalized imaginary','power1','power2','power3'],rows=out),indent=2)+'\n')
