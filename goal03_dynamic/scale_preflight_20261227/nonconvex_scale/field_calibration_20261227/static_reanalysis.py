"""Existing frozen static shell receipts only; no time-odd moments, no new paths.
Nominal finite-step developed-candidate diagnostics, not stationarity/scale certificate.
"""
import numpy as np,json,glob,hashlib
from pathlib import Path
NOISE={9:.0007476619160650642,18:.00043839161449976796,45:.0002236587457687685}
CAM={'A':[(1,0,0),(-1,-1,0),(1,2,0)],'B':[(1,0,0),(-1,-1,0),(2,1,0)]}
POWERS=[1,2,3,4,6,8,12]; RATIOS=[1,2,4,8,16,32]; DT=.004; LMAX=150
EXPECTED={3:'cc495596e6ab8e1498e0f4f043d0ced1011644364d3c1397760585c62978cd4f',4:'a3cbb8d7b51a5ea75eca8ec68346c30241c109975d78ede242c1cbf6fbd42f70',5:'cdafad94291c32741db601c2367bf34c27c8cb05dac98bfb98444ec064d75ed4',6:'06796d50c5a30dbe68d55b6e4f61e5aa5f103d8b3a94f347200949b6cb502b39'}
def keys(R,shell):
 return [(i,j,k)for i in range(-R,R+1)for j in range(-R,R+1)for k in range(-R,R+1)if 9*(i*i+j*j+k*k)==shell]
def mean_se(x):
 x=np.asarray(x,float);return [float(x.mean()),float(x.std(ddof=1)/np.sqrt(len(x)))]
def symmetric_modulus(Z):
 # Z: (time,chain,quadrature). only squared time differences, centered per chain.
 X=Z-Z.mean(0,keepdims=True);var=(X*X).mean((0,2));n=len(X)
 inc=np.array([np.zeros_like(var)]+[((X[d:]-X[:-d])**2).mean((0,2)) for d in range(1,LMAX+1)])
 return var,inc
out={'scope':'Existing four independent static camera shell receipts; exact bytes verified. No new simulation, no time direction contrast, only time-even static norm moments, squared increments and conditional discrete resolvent modulus. Finite burn/step, correlated within chain; SE across independent chains only. No uniform asymptotic certificate.','dt_eff':DT,'lag_max':LMAX,'powers_of_energy':POWERS,'lambda_tau_ratios':RATIOS,'rows':[]}
for R in range(3,7):
 f=next(Path('.').glob(f'R{R}_static_camera*.npz'));assert hashlib.sha256(f.read_bytes()).hexdigest()==EXPECTED[R]
 data=np.load(f,allow_pickle=False);shell={s:data[f'shell{s}'] for s in NOISE}; rr={'R':R,'physical_b':R/3,'sha256':EXPECTED[R],'n_chains':16,'frames_per_chain':4000,'camera':{},'shell_modulus':{}}
 for s,X in shell.items():
  kk=keys(R,s);assert len(kk)==X.shape[-1]; assert np.max(np.abs(X-X[...,::-1].conj()))<1e-12
  W=np.concatenate([X.real,X.imag],axis=-1)*np.sqrt(2/NOISE[s]);v,inc=symmetric_modulus(W)
  acf=1-inc.mean(1)/(2*v.mean());p=np.flatnonzero(acf<np.exp(-1));assert len(p);i=int(p[0]);tau=DT*(i-1+(acf[i-1]-np.exp(-1))/(acf[i-1]-acf[i]));rs=[]
  for k in RATIOS:
   lam=k/tau;rho=np.exp(-lam*DT);weights=(1-rho)*rho**np.arange(LMAX+1)
   # At exact stationary population the missing grid tail <=4 Var, weighted geometric tail. Here plug-in, empirical only.
   mod=(weights[:,None]*inc).sum(0)+4*v*rho**(LMAX+1)
   rs.append({'lambda_tau':k,'lambda_eff':lam,'sqrt_modulus_over_rms_mean_se':mean_se(np.sqrt(mod/v)),'sq_modulus_whitened_per_coordinate_mean_se':mean_se(mod),'grid_tail_weight':rho**(LMAX+1)})
  rr['shell_modulus'][str(s)]={'var_mean_se':mean_se(v),'tau_eff_pooled':tau,'first_lags_acf':acf[:5].tolist(),'modulus':rs}
 for name,vecs in CAM.items():
  ZZ=[]
  for k in vecs:
   s=9*sum(x*x for x in k);i=keys(R,s).index(k);z=shell[s][...,i];ZZ.extend([np.sqrt(2/NOISE[s])*z.real,np.sqrt(2/NOISE[s])*z.imag])
  Z=np.stack(ZZ,axis=-1);energy=np.sum(Z**2,axis=-1)/6
  # film energy per real coordinate with n=5; no time ordering statistic, invariant under reversal
  E5=sum(energy[j:len(energy)-4+j] for j in range(5))/5
  row={}
  for key,U in [('single',energy),('five',E5)]:
   # chain moment mean/SE and pth root of moments; normalization is identical across scales
   row[key]={'mean_se':mean_se(U.mean(0)),'max':float(U.max()),'moments':{str(p):{'mean_SE':mean_se((U**p).mean(0)),'pooled_root':float(np.mean(U**p)**(1/p)),'root_relative_to_mean':float(np.mean(U**p)**(1/p)/U.mean())} for p in POWERS}}
  rr['camera'][name]=row
 out['rows'].append(rr)
Path('static_reanalysis_result.json').write_text(json.dumps(out,indent=2)+'\n')
for r in out['rows']:
 print('R',r['R'],'five roots A',[(p,round(r['camera']['A']['five']['moments'][str(p)]['pooled_root'],2))for p in POWERS], 'B',[(p,round(r['camera']['B']['five']['moments'][str(p)]['pooled_root'],2))for p in POWERS]);print('grid mod ratio per shell',[(s,[round(v['sqrt_modulus_over_rms_mean_se'][0],4) for v in a['modulus']])for s,a in r['shell_modulus'].items()])
