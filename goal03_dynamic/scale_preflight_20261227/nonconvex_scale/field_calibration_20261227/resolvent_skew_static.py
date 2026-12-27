import numpy as np, json,hashlib
from pathlib import Path
DT=.004; L=150; RATIOS=[1,2,4,8,16,32]
rows=[]
for f in sorted(Path('.').glob('*.npz')):
 z=np.load(f,allow_pickle=False);R=int(f.name[1]);rr={'R':R,'shells':[]}
 for k in [9,18,45]:
  X=z[f'shell{k}'];X=X-X.mean(0,keepdims=True);var=(abs(X)**2).mean((0,2));C=np.array([((X[t:]*X[:len(X)-t].conj()).real).mean((0,2))/var for t in range(L+1)])
  acf=C.mean(1);i=int(np.flatnonzero(acf<np.exp(-1))[0]); tau=DT*(i-1+(acf[i-1]-np.exp(-1))/(acf[i-1]-acf[i])); vals=[]
  for s in RATIOS:
   r=np.exp(-DT*s/tau);idx=np.arange(L+1);a=(1-r)*r**idx;b=(idx+1)*(1-r)**2*r**idx
   c1=(a[:,None]*C).sum(0);c2=(b[:,None]*C).sum(0);t1=r**(L+1);t2=r**(L+1)*((L+2)*(1-r)+r)
   hi=np.maximum(0,.5*((c1+t1)-(c2-t2)));lo=np.maximum(0,np.maximum(0,c1-t1)**2-(c2+t2));
   vals.append({'lambda_tau':s,'upper_sqrt_skew_norm_over_rms':float(np.sqrt(hi).mean()),'lower_sqrt_skew_norm_over_rms':float(np.sqrt(lo).mean()),'upper_sq_mean_se':[float(hi.mean()),float(hi.std(ddof=1)/4)],'lower_sq_mean_se':[float(lo.mean()),float(lo.std(ddof=1)/4)],'tail_weights':[t1,t2]})
  rr['shells'].append({'shell':k,'tau':tau,'data':vals})
 rows.append(rr)
Path('resolvent_skew_static_result.json').write_text(json.dumps({'scope':'time-symmetric static ACF plug-in discrete geometric resolvent bound; analytic stationary missing-lag tail only; sample uncertainty and continuum error not enclosed','rows':rows},indent=2)+'\n')
for r in rows: print(r['R'],[(k['shell'],[round(z['upper_sqrt_skew_norm_over_rms'],4) for z in k['data']])for k in r['shells']])
