"""Original static preflight: full-band mean power and finite spectral contrasts.
Existing authorized archive only, not an asymptotic or critical-length proof."""
import sys,json
from pathlib import Path
import numpy as np
d=Path(sys.argv[1]); z=np.load(d/'STATIC_DEVELOPMENT.npz'); k=z['keys']; K=z['K']; x=z['physical_scalar']; V=64; R=4; a=.18*np.sqrt(3); n=z['stat_count']
rows=[]
for rate in range(2):
 for mi,tau in enumerate(z['taus']):
  m=z['full_sum'][rate,mi].mean(0)/n; sq=z['full_square_sum'][rate,mi].mean(0)/n
  pow=R**2*(sq-abs(m)**2); G=sq*K/(9*R**3); high=K>=9*R**2/4
  q,A,gt,C,_,_,_,_,_,b,_,_=np.moveaxis(x[:,rate,mi],-1,0)
  jj=[]
  for j in (0,1,2,3):
   mask=(np.count_nonzero(k,axis=1)==1)&(np.max(abs(k),axis=1)==j) if j else (K==0)
   jj.append(float(pow[mask].mean()))
  rows.append(dict(rate=['coarse','fine'][rate],tau=float(tau),collinear_P=jj,
   cusp_contrast=(5*jj[1]-8*jj[2]+3*jj[3])*R/2,
   curvature_contrast=(jj[1]-2*jj[2]+jj[3])*R**2,
   G_full=float(G.sum()),G_high=float(G[high].sum()),G_low=float(G[~high].sum()),
   source_aG_full=float(a*gt.mean()),source_C_div18=float(C.mean()/18),
   source_qA_div6=float(np.mean(q*A)/6),source_q3_div18=float(np.mean(q**3)/18),
   source_tau_q=float(tau*q.mean()),mean_bq=float(b.mean()),
   direct_power_G_consistency=float(G.sum()-gt.mean())))
(d/'SPECTRUM_POSTHOC.json').write_text(json.dumps(dict(scope='finite R4 development; not inference; cusp contrast at three non-infinitesimal momenta cannot certify a cusp and not a replacement for frozen xi',rows=rows),indent=2))
