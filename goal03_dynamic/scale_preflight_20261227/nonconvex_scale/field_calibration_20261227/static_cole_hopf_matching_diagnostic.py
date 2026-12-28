"""No new samples: compare physical φ and exact projected transformed Y
cross-energy overlap on prior unordered active full-state diagnostic.
Not observed-camera response, not population or RG projection proof."""
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H
from pathlib import Path
import numpy as np,hashlib,json
P=Path(__file__).parent
rows=[]
for R in (3,4,5):
 M=FieldStrang(R,*PARAM[R],H).model;g=float(M.g);shells=[9,18,45];ids=[np.flatnonzero(M.K==k)for k in shells]
 # independent raw roots loaded only for equal-time summaries; cross-root mean center
 data=[];shas=[]
 for seed in SEEDS[R]:
  f=P/f'R{R}_static_drift_{seed}_snapshots.npz';receipt=json.load(open(P/f'R{R}_static_drift_{seed}_receipt.json'));assert hashlib.sha256(f.read_bytes()).hexdigest()==receipt['sha256'];shas.append(receipt['sha256'])
  arr=np.load(f)['snapshots'];flat=arr.reshape(-1,M.N);pieces=[]
  for j in range(0,len(flat),12):
   X=flat[j:j+12];field=M.field(X);Y=M.modes(np.expm1(g*field)/g);EY=M.modes(M.field(Y)**2)
   # independent exp numerical resolution fixture: compare Taylor jet through order12.
   z=g*field;pol=np.zeros_like(field);term=np.ones_like(field)
   for n in range(1,13):term=term*z/n;pol+=term/g
   check=float(np.max(abs(Y-M.modes(pol))));assert check<1e-11,(R,check)
   # record φ,Y,EY; subsequently centered-energy = EY−2*μ_Y0*Y (nonzero k).
   pieces.append(np.stack([X,Y,EY],axis=-1))
  q=np.concatenate(pieces).reshape(arr.shape+(3,));data.append(q)
 for j,seed in enumerate(SEEDS[R]):
  q=data[j];other=data[1-j]
  for lev in range(2):
   ym=other[lev,:,:,M.i0,1].real.mean() # cross-root center, fixed separately by level
   r=[]
   for k,id0 in zip(shells,ids):
    x=q[lev,:,:,id0,0];y=q[lev,:,:,id0,1];e=q[lev,:,:,id0,2]-2*ym*y
    def stat(sel):
     a=x[:,sel];b=y[:,sel];c=e[:,sel];v=np.mean(abs(c)**2)
     ca=np.mean((a*c.conj()).real);cb=np.mean((b*c.conj()).real)
     # physical inverse readout difference coefficient and transformed residual energy contamination
     return np.array([ca,cb,v,-2*ca/v,2*cb/v,2*(cb-ca)/v])
    ix=np.arange(x.shape[1]);v=stat(ix);jk=np.stack([stat(ix[ix!=k0])for k0 in ix]);se=np.sqrt((len(ix)-1)*np.mean((jk-jk.mean(0))**2,axis=0))
    r.append(dict(shell=k,point=v.tolist(),chain_jackknife_SE=se.tolist(),orbit_count=len(id0)))
   row=dict(R=R,seed=seed,level=['coarse','fine'][lev],g=g,cross_root_Y0_mean=float(ym),raw_sha256=shas[j],shells=r);rows.append(row);print(R,seed,lev,[(a['shell'],a['point'][3:6],a['chain_jackknife_SE'][3:6])for a in r],flush=True)
 (P/'STATIC_COLE_HOPF_MATCHING_DIAGNOSTIC.json').write_text(json.dumps(dict(scope='prior authorized unordered active static full-state diagnostics, exact projected Cole Hopf numerical exp, cross-root zero center; not physical camera measurements or population/RG proof',columns=['Cov φ,E_Y','Cov Y,E_Y','Var E_Y','−2Cov φ,E_Y/Var','2Cov Y,E_Y/Var','2(Cov Y−Cov φ,E_Y)/Var'],rows=rows),indent=2)+'\n')
