"""Analyze only approved development output, without physical integrations.
Reports nominal moments, never confidence or true stationary/continuum certificate."""
import argparse,json
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument("directory");a=p.parse_args()
d=Path(a.directory);raw=np.load(d/"STATIC_DEVELOPMENT.npz");receipt=json.loads((d/"RECEIPT.json").read_text())
if not receipt["coarse_complete"]:raise SystemExit("partial run; no summary as complete")
x=raw["physical_scalar"]; R=int(receipt['size_R']);V=R**3;dt=R*R*receipt['step_coarse'];dec=np.exp(-dt);drop=int(np.ceil(1.5*np.log(V)/dt));taus=raw["taus"]
def filt(x):
 y=np.empty_like(x);y[0]=0
 for t in range(1,len(x)):y[t]=dec*y[t-1]+(1-dec)*x[t-1]
 return y[drop:]
rows=[]
for rate in range(2):
 for j,tau in enumerate(taus):
  arr=x[:,rate,j];q,A,G,C,D4,B,E5,R2,Z,b,f,Lf=np.moveaxis(arr,-1,0)
  m=q.mean();W=q-m;S=np.mean(W**2);chi=V*S;Hm=.18*np.sqrt(3)*G-C/18-m*A/6;Rres=Hm+Lf
  T_f=np.var(f-Lf);cH=np.mean(W*(Hm-Hm.mean()));Rcov=np.mean(W*(Rres-Rres.mean()))
  fB=filt(b);qf=filt(q);bandpass=V*np.mean((q[drop:]-qf)**2)
  fr=filt(Rres);ff=filt(f);combined=fr-f[drop:]+ff
  # Fixed physical time window lag grid; paired endpoint dt and fixed 1(s)-unit horizon.
  lags=range(1,round(1/dt)+1);force=[]
  for h in lags:
   hs=Hm[h:]-Hm[:-h];dA=A[h:]-A[:-h]
   force.append(V*np.mean(filt(hs-W[:-h]*dA/6)**2))
  edges=np.array([-np.inf,-2,-1,-.5,0,.5,1,2,np.inf]);z=W/np.sqrt(S);bins=[]
  for lo,hi in zip(edges[:-1],edges[1:]):
   sel=(z>=lo)&(z<hi);count=sel.sum();bins.append({"lo":str(lo),"hi":str(hi),"weight":float(sel.mean()),"mean":float(Rres[sel].mean()) if count else None})
  Ubinned=sum(v["weight"]*(v["mean"]-Rres.mean())**2 for v in bins if v["mean"] is not None)
  mu=raw["full_sum"][rate,j].sum(axis=0)/(raw["stat_count"]*4)
  sq=raw["full_square_sum"][rate,j].sum(axis=0)/(raw["stat_count"]*4)
  power=R**2*(sq-abs(mu)**2);shells=[]
  for K in sorted(set(raw["K"].tolist())):
   mask=raw["K"]==K;shells.append({"K_eng":int(K),"count":int(mask.sum()),"connected_power":float(power[mask].mean())})
  S1=shells[1]["connected_power"]
  xi_L=np.sqrt(max(0,chi/S1-1))/(2*np.pi)
  rows.append({"rate":"coarse" if rate==0 else "fine","tau":float(tau),"m":float(m),"chi":float(chi),"S":float(S),"chain_mean":q.mean(0).tolist(),"chain_chi":(V*q.var(0)).tolist(),"binder":float(1-np.mean(W**4)/(3*S*S)),"xi_over_L":float(xi_L),"VPb_nominal":float(V*np.mean(fB*fB)),"q_bandpass_nominal":float(bandpass),"VFh_filtered_nominal":float(np.mean(force)),"C_H":float(cH),"R_cov":float(Rcov),"V_Tf":float(V*T_f),"V_U_R_binning_lower_empirical":float(V*Ubinned),"bins":bins,"shells":shells})
(d/"NOMINAL_ANALYSIS.json").write_text(json.dumps({"scope":"finite burn, finite steps, development point estimates; conditional binning lower is empirical only; no Gate D","rows":rows},indent=2))

