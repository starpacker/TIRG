"""Read-only derived R56 controlled susceptibility/spectrum, no data acquisition."""
import json,numpy as np
from pathlib import Path
p=Path(__file__).resolve().parent.parent/'ROUND_56'/'SUMMARY.json'
d=json.loads(p.read_text());r=[]
for tau in [-.234,-.15625]:
 for typ in ['raw','cv']:
  rows=[x for x in d['rows'] if x['tau']==tau and x['rate']=='fine']
  assert [x['R'] for x in rows]==[4,5]
  def one(x,q,fit):
   return float(np.sqrt(x[q]['chi_cross']/x[fit]['P1']-1)/(2*np.pi))
  pts=[{'R':x['R'],'main':one(x,'q_'+typ,typ+'_fit'),'loo':[one(y,typ+'_q',typ+'_fit') for y in x['leave_one']]} for x in rows]
  rr=[1.25*b/a for a in pts[0]['loo'] for b in pts[1]['loo']]
  r.append(dict(tau=tau,type=typ,q=pts,ratio=1.25*pts[1]['main']/pts[0]['main'],min=min(rr),max=max(rr)))
print(json.dumps(r,indent=2))
