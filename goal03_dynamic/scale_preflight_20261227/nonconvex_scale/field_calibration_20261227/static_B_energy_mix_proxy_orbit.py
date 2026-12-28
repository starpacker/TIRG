"""Symmetry-exact cube orbit average of same B static observable, not larger
camera: uses existing full-state unordered diagnostic only to estimate one
ensemble moment. Frozen generic OU Poisson control, no physical acquisition."""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,CAM,NOISE,drift
from pathlib import Path
from itertools import product,permutations
import numpy as np,hashlib,json
P=Path(__file__).parent;out=[]
for R in (3,4,5):
 M=FieldStrang(R,*PARAM[R],H).model;ps=CAM['B'];rot=set(tuple(tuple(sig[j]*k[perm[j]]for j in range(3))for k in ps)for perm in permutations(range(3))for sig in product((-1,1),repeat=3));assert len(rot)==24
 ids=np.array([[M.idx[p]for p in v]for v in sorted(rot)]);k0=M.K[ids[0]];assert np.all(M.K[ids]==k0)
 rate=k0+float(M.m[0]);omega=rate.sum();noise=np.array([NOISE[int(k)]for k in k0]);rows=[]
 for seed in SEEDS[R]:
  f=P/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.load(open(P/f'R{R}_static_drift_{seed}_receipt.json'));assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['sha256']
  arr=np.load(f)['snapshots'];flat=arr.reshape(-1,M.N);B=np.concatenate([drift(M,flat[i:i+12])for i in range(0,len(flat),12)]).reshape(arr.shape)
  z=arr[...,ids];b=B[...,ids];dz=b+z*rate
  y=z.copy();y[...,0]=y[...,0].conj();dy=dz.copy();dy[...,0]=dy[...,0].conj()
  raw=np.prod(y,axis=-1).real.mean(axis=-1)
  ctl=(sum(dy[...,j]*np.prod(y[...,np.arange(3)!=j],axis=-1)for j in range(3)).real/omega).mean(axis=-1)
  power=(abs(z)**2).mean(axis=-2)
  for lev in range(2):
   def stat(sel):
    a=raw[lev,:,sel].mean();c=ctl[lev,:,sel].mean();pow0=power[lev,:,sel,:].mean(axis=(0,1));norm=np.sqrt(np.prod(pow0+noise))
    return np.array([a,c,a/norm,c/norm,*pow0])
   ix=np.arange(arr.shape[2]);v=stat(ix);jk=np.stack([stat(ix[ix!=k])for k in ix]);se=np.sqrt((len(ix)-1)*np.mean((jk-jk.mean(axis=0))**2,axis=0))
   rows.append(dict(R=R,seed=seed,level=['coarse','fine'][lev],point=v.tolist(),chain_jackknife_SE=se.tolist(),raw_sha256=rec['sha256'],omega=float(omega),variance_ratio_orbit_raw_over_control=float(raw[lev].var()/ctl[lev].var())))
  print(R,seed,[(a['level'],a['point'][2:4],a['chain_jackknife_SE'][2:4],a['variance_ratio_orbit_raw_over_control'])for a in rows[-2:]],flush=True)
 out.extend(rows);(P/'STATIC_B_ENERGY_MIX_PROXY_ORBIT.json').write_text(json.dumps(dict(scope='same-camera equal-time p-proxy via exact cube orientation ensemble invariance in already-approved unordered full-state active diagnostic; not additional physical measurement channels, not population proof, no arrow',columns=['raw real','control real','normalized raw','normalized control','power1','power2','power3'],rows=out),indent=2)+'\n')
