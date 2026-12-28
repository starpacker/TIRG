"""Read-only diagnostics from previously approved static chain segment summaries only."""
from pathlib import Path
import json,math
import numpy as np
p=Path(__file__).parent
src=json.load(open(p/'STATIC_CHAIN_SEGMENTS.json'));out=json.load(open(p/'JACOBIAN_DIAGNOSTIC.json'))
for d,r in zip(src,out['rows']):
 n=d['n'];T=math.ceil(round(d['sample']/d['h'])/2);size=[len(z) for z in np.array_split(np.arange(T),3)]
 def stat(row,drop=None):
  w=m=s0=s1=0.
  for j in range(n):
   if j==drop:continue
   for k,(a,b,c) in enumerate(row['chain_segment_stats'][3*j:3*j+3]):
    v=size[k];w+=v;m+=v*a;s0+=v*(b+a*a);s1+=v*c
  m/=w;s0=s0/w-m*m;s1/=w
  return m,math.sqrt(max(0,s0/s1-1))/(2*math.pi)
 def jac(vals):
  dr=d['params'][2][0]-d['params'][1][0];dh=d['params'][4][1]-d['params'][3][1]
  mh,ch=(np.array(vals[4])-vals[3])/dh;mr,cr=(np.array(vals[2])-vals[1])/dr
  det=mh*cr-mr*ch
  return [mh,mr,ch,cr,det,cr/det,-ch/det]
 full=[stat(x)for x in d['rows']]
 assert np.max(np.abs(np.array(full)-np.array([[x['mean_zero'],x['xi_over_L']]for x in d['rows']])))<1e-12
 point=np.array(jac(full));loo=np.array([jac([stat(x,j)for x in d['rows']])for j in range(n)]);se=np.sqrt((n-1)/n*np.sum((loo-loo.mean(0))**2,axis=0));t=2.5705818356 if n==6 else 2.364624251
 ci=np.array([point-t*se,point+t*se]).T
 assert np.max(np.abs(point-r['point']))<1e-12
 assert np.max(np.abs(loo-r['loo']))<1e-12
 assert np.max(np.abs(se-r['SE']))<1e-12
 assert np.max(np.abs(ci-r['nominal_t95']))<1e-12
 print(d['R'],d['tag'],point[:5],ci[4],np.linalg.norm(point[5:]),-2/d['kappa']*point[5:])
