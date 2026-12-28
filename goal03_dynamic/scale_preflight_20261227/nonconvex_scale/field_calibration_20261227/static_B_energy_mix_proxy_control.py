"""Static p proxy with generic frozen OU Poisson stationarity control.
Only existing unordered active snapshots; no arrow acquisition. Not a
population certificate (finite-step and finite-burn uncertainty retained)."""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,CAM,NOISE,drift
from pathlib import Path
import numpy as np,hashlib,json
P=Path(__file__).parent;out=[]
for R in (3,4,5):
 M=FieldStrang(R,*PARAM[R],H).model;ids=[M.idx[p]for p in CAM['B']];noise=np.array([NOISE[int(M.K[k])]for k in ids]);rate=M.K[ids]+float(M.m[0]);omega=rate.sum();rows=[]
 for seed in SEEDS[R]:
  f=P/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.load(open(P/f'R{R}_static_drift_{seed}_receipt.json'));assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['sha256']
  arr=np.load(f)['snapshots'];z=arr[...,ids];sarr=np.reshape(arr,(-1,M.N));b=np.concatenate([drift(M,sarr[i:i+12])[:,ids]for i in range(0,len(sarr),12)]).reshape(z.shape)
  dz=b+z*rate
  y=np.stack([z[...,0].conj(),z[...,1],z[...,2]],axis=-1);dy=np.stack([dz[...,0].conj(),dz[...,1],dz[...,2]],axis=-1)
  raw=y.prod(axis=-1).real
  ctl=sum(dy[...,j]*np.prod(y[...,np.arange(3)!=j],axis=-1)for j in range(3)).real/omega
  power=abs(z)**2
  for lev in range(2):
   def stat(sel):
    a=raw[lev,:,sel].mean();c=ctl[lev,:,sel].mean();power0=power[lev,:,sel,:].mean(axis=(0,1));norm=np.sqrt(np.prod(power0+noise))
    return np.array([a,c,a/norm,c/norm,*power0])
   ix=np.arange(z.shape[2]);v=stat(ix);jk=np.stack([stat(ix[ix!=k])for k in ix]);se=np.sqrt((len(ix)-1)*np.mean((jk-jk.mean(axis=0))**2,axis=0))
   rows.append(dict(R=R,seed=seed,level=['coarse','fine'][lev],point=v.tolist(),chain_jackknife_SE=se.tolist(),raw_sha256=rec['sha256'],omega=float(omega),variance_ratio_raw_over_control=float(raw[lev].var()/ctl[lev].var())))
  print(R,seed,[(a['level'],a['point'][2:4],a['chain_jackknife_SE'][2:4],a['variance_ratio_raw_over_control'])for a in rows[-2:]],flush=True)
 out.extend(rows)
 (P/'STATIC_B_ENERGY_MIX_PROXY_CONTROL.json').write_text(json.dumps(dict(scope='same original B static proxy, deterministic OU generator stationarity control on previously approved unordered active data; diagnostic only, no arrow data or confirmation',columns=['raw real','control real','normalized raw','normalized control','power1','power2','power3'],rows=out),indent=2)+'\n')
