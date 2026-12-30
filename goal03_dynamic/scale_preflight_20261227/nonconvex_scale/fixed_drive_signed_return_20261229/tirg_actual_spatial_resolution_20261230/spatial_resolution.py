"""Actual original same-time connected spatial covariance from archived modes only.
Descriptive fixed real-space distance/filter diagnostics, no fitted critical length.
"""
import numpy as np,itertools,json
from pathlib import Path
base=Path('/workspace/scratch/4872c398e3bc')
dirs={4:'first_gate_R4_static_preflight_raw_20261230',5:'first_gate_R5_matched_raw_20261230',6:'first_gate_R6_replacement_raw_20261230'}
idx=np.array(list(itertools.product(range(4),repeat=4)));W=np.stack([(idx==i).sum(1)/4 for i in range(4)],1)
W=np.vstack([np.full(4,.25),W]);rgrid=np.linspace(0,1.2,241)
fixed=np.array([0,.2,.4,.6,.8,1.0,1.2])
filters=[0,.15,.25]
def crossing(c,level):
 jj=np.flatnonzero(c<=level)
 if not len(jj):return np.nan
 k=jj[0]
 if k==0:return 0.
 return rgrid[k-1]+(rgrid[k]-rgrid[k-1])*(c[k-1]-level)/(c[k-1]-c[k])
def sm(x):
 x=np.asarray(x);return dict(point=float(x[0]),q025=float(np.nanquantile(x[1:],.025)),q975=float(np.nanquantile(x[1:],.975)))
rows=[]
for R,d in dirs.items():
 p=base/d
 if not (p/'RECEIPT.json').exists() or not json.loads((p/'RECEIPT.json').read_text()).get('coarse_complete'):continue
 z=np.load(p/'STATIC_DEVELOPMENT.npz');n=int(z['stat_count']);K=z['K'];kx=z['keys']*9/R;Kp=np.sum(kx*kx,axis=1);V=R**3
 # axis-average physical separation, not radial continuum assumed
 M=np.mean(np.cos(kx[:,:,None]*rgrid[None,None,:]),axis=1)
 for rate in range(2):
  for i,t in enumerate(z['taus']):
   if t not in (-.234,-.15625):continue
   mean=W@z['full_sum'][rate,i]/n;sq=W@z['full_square_sum'][rate,i]/n;P=R**2*(sq-abs(mean)**2)
   chi=P[:,K==0][:,0];ratio=P[:,K==9].mean(1)/chi
   row=dict(R=R,rate=['coarse','fine'][rate],tau=float(t),first_shell_ratio=sm(ratio),first_shell_below_half_fraction=float(np.mean(ratio[1:]<.5)),filters=[])
   for ell in filters:
    C=(P*np.exp(-ell**2*Kp))@M/V
    normalized=C/C[:,0:1]
    half=np.array([crossing(c,.5) for c in normalized]);efold=np.array([crossing(c,np.exp(-1)) for c in normalized])
    row['filters'].append(dict(filter_width=ell,first_real_space_half=sm(half),first_real_space_e_fold=sm(efold),fixed_r=fixed.tolist(),C_point=C[0,::40].tolist(),normalized_point=normalized[0,::40].tolist(),tail_C_point=float(C[0,-1]),zero_mode_fraction_at_origin=float(chi[0]/V/C[0,0])))
   rows.append(row)
print(json.dumps(dict(scope='observed finite-burn connected Fourier covariance in physical box L=2πR/9. All filters/ranges descriptive; no infinite-volume critical length or formal CI. Whole-chain resampling estimates only.',rows=rows),indent=2))
