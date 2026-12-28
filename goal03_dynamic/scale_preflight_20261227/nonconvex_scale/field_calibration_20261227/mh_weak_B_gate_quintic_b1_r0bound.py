from mh_weak_B_gate_harmonic_guard import exact_build
from mh_weak_B_gate_local5_low_product import decode
from mh_weak_B_short_time_selection import tri
from mh_augmented_direction_covariance import W,K
from fractions import Fraction as F
from itertools import combinations
from collections import Counter,defaultdict
from mpmath import iv
from pathlib import Path
import json
iv.dps=40;I=iv.mpf;V=set(q for t in tri for q in t)
def ir(x):return I(x.numerator)/x.denominator
def main():
 A,_=exact_build();wn=defaultdict(F);wd=defaultdict(lambda:defaultdict(F))
 for t,c in A.items():
  src=[i for i in t if i<123];d=len(src);m=3-d
  norm=c*c
  for i in t:norm*=1/(F(int(K[i]))+F(18,10))if i<123 else F(1,500)
  for q in Counter(t).values():
   import math
   norm*=math.factorial(q)
  wn[d,m]+=norm
  for r in range(1,d+1):
   for a in combinations(src,r):wd[d,m,r][a]+=norm
 pp=json.loads(Path('MH_WEAK_B_GATE_B1_R0_WICK.json').read_text())
 pd=defaultdict(dict)
 for l in Path('MH_WEAK_B_GATE_B1_R0_DIAG.txt').read_text().splitlines():
  e,H,r,k,v=l.split();e,H,r=int(e),int(H),int(r);pd[e,H,r][decode(int(k),r)]=I(v)*I('1.000001')
 tot=I(0);results=[]
 for (d,m),val in wn.items():
  for row in pp['rows']:
   e,H=row['common'],row['other']
   if e+H!=5:continue
   u=ir(val)*I(str(row['guarded_display']))*I('1.000001');parts=[float(u.b)]
   for r in range(1,min(d,e)+1):
    a=wd[d,m,r];b=pd[e,H,r];C=defaultdict(lambda:I(0))
    for tup,pv in b.items():
     if tup not in a:continue
     charge=tuple(sum(int(W[k,i])for k in tup)for i in range(3));C[charge]+=iv.sqrt(ir(a[tup])*pv)
    z=sum(v*v for v in C.values());parts.append(float(z.b));u+=z
   tot+=u;results.append(dict(W=[d,m],P=[e,H],parts=parts,L2=float(iv.sqrt(u).b)))
 out=dict(scope='reference B1 degree8 no-cross charge-block diagonal rigorous bound conditional on audited B1 integer data',variance_upper=float(tot.b),L2_upper=float(iv.sqrt(tot).b),rows=results)
 print(out['L2_upper'],flush=True);Path('MH_WEAK_B_GATE_B1_R0_TIGHT.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
