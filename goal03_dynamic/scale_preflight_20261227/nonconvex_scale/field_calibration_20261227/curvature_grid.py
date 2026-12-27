import numpy as np,glob,json,hashlib
from pathlib import Path
N={9:.0007476619160650642,18:.00043839161449976796,45:.0002236587457687685};dt=.004
out=[]
for f in sorted(Path('.').glob('*.npz')):
 R=int(f.name[1]);data=np.load(f,allow_pickle=False);row={'R':R,'rows':[]}
 for k in N:
  Z=data[f'shell{k}'];mu=Z.mean(0,keepdims=True);Z=Z-mu
  c0=(abs(Z)**2).mean((0,2));c1=(Z[1:]*Z[:-1].conj()).real.mean((0,2));c2=(Z[2:]*Z[:-2].conj()).real.mean((0,2))
  def mse(v):return [float(v.mean()),float(v.std(ddof=1)/np.sqrt(len(v)))]
  # compare only lag-grid curvature, not derivative at zero
  d2=(c2-2*c1+c0)/c0
  a_lower=(c1*c1/c0-c2)/c0
  row['rows'].append({'shell':k,'curvature_discrete_over_var':mse(d2),'curvature_eff_second_difference':mse(d2/dt**2),'skew_lower_discrete_proxy':mse(a_lower)})
 out.append(row)
Path('curvature_grid_result.json').write_text(json.dumps({'scope':'existing time-symmetric raw static lags; no continuum derivative or arrow test claimed','rows':out},indent=2)+'\n')
for r in out: print(r['R'],[(x['shell'],x['curvature_discrete_over_var'],x['skew_lower_discrete_proxy'])for x in r['rows']])
