"""Same authorized R4/R5/R6 static archive, fixed-degree diagnostics only.
Whole-chain held out; nonnegative direct risk and moment-form audit. No integrations."""
import numpy as np,json,sys
from pathlib import Path
d=Path(sys.argv[1]);r=json.loads((d/'RECEIPT.json').read_text());R=int(r.get('size_R',4));V=R**3
Kcaps={4:{-.234:1.225,-.20:1.148,-.175:1.093,-.15625:1.053},5:{-.234:1.233,-.20:1.156,-.175:1.101,-.15625:1.061},6:{-.234:1.245,-.20:1.169,-.175:1.114,-.15625:1.074}}
z=np.load(d/'STATIC_DEVELOPMENT.npz');x=z['physical_scalar']
rows=[]
for rate in range(2):
 for j,t in enumerate(z['taus']):
  q,A,G,C,*_,b,f,Lf=np.moveaxis(x[:,rate,j],-1,0);S=q.var();chi=V*S;Lam=t+np.mean(q*q+A)/6;K=Kcaps[R][float(t)];th=Lam**2/K
  fits=[]
  for deg in [1,3]:
   risks=[]
   for i in range(q.shape[1]):
    sel=np.arange(q.shape[1])!=i;m=q[:,sel].mean();s=q[:,sel].std()
    train=(q[:,sel].reshape(-1)-m)/s;y=b[:,sel].reshape(-1)
    M=np.vander(train,deg+1,increasing=True);coef=np.linalg.lstsq(M,y,rcond=None)[0]
    u=(q[:,i]-m)/s;p=np.vander(u,deg+1,increasing=True)@coef
    der=np.vander(u,deg,increasing=True)@(coef[1:]*np.arange(1,deg+1)/s)
    risk=V*np.mean((b[:,i]-p)**2);moment=V*np.mean(b[:,i]**2+p*p)+2*np.mean(der)
    risks.append(dict(held_chain=i,training_mean=float(m),training_scale=float(s),frozen_coef=coef.tolist(),direct_risk=float(risk),moment_form=float(moment),stationary_moment_discrepancy=float(moment-risk),risk_over_nominal_threshold=float(risk/th)))
   fits.append(dict(degree=deg,heldout=risks,pooled_direct_risk=float(np.mean([r['direct_risk'] for r in risks])),pooled_ratio=float(np.mean([r['risk_over_nominal_threshold'] for r in risks]))))
  rows.append(dict(R=R,rate=['coarse','fine'][rate],tau=float(t),Lambda=float(Lam),K=K,threshold=float(th),chi=float(chi),V_Eb2_minus_1_over_chi=float(V*np.mean(b*b)-1/chi),fits=fits))
(d/'HELDOUT_FORCE_POSTHOC.json').write_text(json.dumps(dict(scope='whole-chain held-out finite-burn descriptive risk only; arbitrary fixed q predictor is population upper risk, finite empirical estimate not strict confidence; moment form discrepancy is a stationarity audit; no physical integrations',rows=rows),indent=2))
