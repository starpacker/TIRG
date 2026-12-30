"""Exact four-chain resampling distribution. Descriptive finite-burn only.
Never resample frames or claim population/continuum confidence. No propagation."""
import numpy as np,itertools,json,sys
from pathlib import Path
base=Path('/workspace/scratch/4872c398e3bc')
dirs={4:'first_gate_R4_static_preflight_raw_20261230',5:'first_gate_R5_matched_raw_20261230',6:'first_gate_R6_replacement_raw_20261230'}
idx=np.array(list(itertools.product(range(4),repeat=4)),int); W=np.stack([(idx==i).sum(1)/4 for i in range(4)],1)
def load(R):
 p=base/dirs[R];z=np.load(p/'STATIC_DEVELOPMENT.npz');n=int(z['stat_count']);out={}
 for rate in range(2):
  for j,t in enumerate(z['taus']):
   if t not in (-.234,-.15625):continue
   x=z['physical_scalar'][:,rate,j];q,A,G,C,*_=np.moveaxis(x,-1,0)
   # Resample independent trajectory labels; four time means per quantity.
   m=lambda a:W@np.mean(a,axis=0)
   Q=m(q);S=m(q*q)-Q**2;chi=R**3*S
   def cov(a):return (m(q*a)-Q*m(a))/S
   ell=t+m(A)/6+cov(q**3)/18
   ba=-(m(q*q*A)-Q*m(q*A)-m(A)*S)/(6*S)
   bg=.18*np.sqrt(3)*cov(G);bc=-cov(C)/18;loop=(ba+bg+bc)/ell
   K=z['K'];mask=K==9
   mu=W@z['full_sum'][rate,j][:,mask]/n
   sq=W@z['full_square_sum'][rate,j][:,mask]/n
   p1=R**2*np.mean(sq-abs(mu)**2,axis=1)
   xi=np.sqrt(np.maximum(0,chi/p1-1))*R/9
   out[(rate,float(t))]=dict(chi=chi,xi=xi,loop=loop,net=ell-ba-bg-bc)
 return out
def summary(x):
 return dict(q025=float(np.quantile(x,.025)),median=float(np.median(x)),q975=float(np.quantile(x,.975)),mean=float(np.mean(x)))
data={}
for r,d in dirs.items():
 if (base/d/'RECEIPT.json').exists() and json.loads((base/d/'RECEIPT.json').read_text()).get('coarse_complete'):data[r]=load(r)
rows=[]
for r,x in data.items():
 for (rate,t),v in x.items():
  row=dict(R=r,rate=['coarse','fine'][rate],tau=t,**{k:summary(y) for k,y in v.items()})
  if r!=4:
   old=data[4][(rate,t)]
   for k in ['chi','xi']:
    rat=v[k][:,None]/old[k][None,:]
    row[k+'_ratio_vs_R4']=summary(rat);row[k+'_ratio_lt1_fraction']=float(np.mean(rat<1))
    row[k+'_ratio_ge_benchmark_fraction']=float(np.mean(rat>=(r/4)**(2 if k=='chi' else 1)))
  rows.append(row)
print(json.dumps(dict(scope='finite-burn exact whole-chain resampling descriptive quantiles; four independent chains per R, masses and step sizes paired, no formal population confidence',rows=rows),indent=2))
