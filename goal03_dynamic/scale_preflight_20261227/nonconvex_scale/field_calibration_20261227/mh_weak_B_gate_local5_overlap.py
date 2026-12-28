"""Visible-overlap chaos product norm for W_lin times local degree-5 term."""
from mh_weak_B_gate_harmonic_guard import exact_build
from math import factorial,comb,sqrt
from collections import defaultdict,Counter
import numpy as np,json
from pathlib import Path
from mh_augmented_direction_covariance import K
from mh_weak_B_short_time_selection import tri
N=123
def Wnorms():
 W,_=exact_build();norms=defaultdict(float)
 for t,c in W.items():
  # Triad contains no conjugate pair, hence no internal contractions.
  assert not any(t[i]//N==t[j]//N and t[i]%N+t[j]%N==122 for i in range(3) for j in range(i+1,3))
  ne=sum(a>=N for a in t)
  z=float(c)**2
  for a in t:z*=1/(K[a]+1.8) if a<N else .002
  for m in Counter(t).values():z*=factorial(m)
  norms[3-ne]+=z
 return norms
def C(d,e):
 return sqrt(sum((factorial(r)*comb(d,r)*comb(e,r))**2*factorial(d+e-2*r)/(factorial(d)*factorial(e)) for r in range(min(d,e)+1)))
def run():
 p=json.loads(Path('MH_WEAK_B_GATE_LOCAL5_WICK.json').read_text());W=Wnorms()
 # common source chaos degree d of W, e of P; W independent noise degree 3-d.
 # P orthogonal remaining dimensions degree H, so sum only e for fixed H,
 # with product-formula contraction bound C(d,e).
 vals={}
 for d,v in W.items():
  rr=[]
  for H in range(6):
   z=sum(C(d,row['common'])*sqrt(row['guarded_display']) for row in p['rows'] if row['other']==H)
   rr.append(v*z*z)
  vals[str(d)]=rr
 full=sqrt(sum(sum(v) for v in vals.values()))
 # Tighter bound: split output common chaos degree j and only sum overlapping r.
 # Each term has resultant j=d+e−2r, orthogonal to other degrees.
 detail={}
 for d,v in W.items():
  rr=[]
  for H in range(6):
   ss=defaultdict(float)
   for row in p['rows']:
    e=row['common']
    if row['other']!=H:continue
    for r in range(min(d,e)+1):
     j=d+e-2*r
     c=factorial(r)*comb(d,r)*comb(e,r)*sqrt(factorial(j)/(factorial(d)*factorial(e)))
     ss[j]+=c*sqrt(row['guarded_display'])
   rr.append(v*sum(z*z for z in ss.values()))
  detail[str(d)]=rr
 sharper=sqrt(sum(sum(v)for v in detail.values()))
 out=dict(scope='analytic product-formula bound, polynomial coefficients exact integer, numerical accumulation diagnostic',W_chaos_squared=dict(W),P_total_L2=sqrt(sum(r['variance']for r in p['rows'])),triangle_overlap=full,resultant_orthogonality_overlap=sharper,detail=detail)
 print(out,flush=True);Path('MH_WEAK_B_GATE_LOCAL5_OVERLAP.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
