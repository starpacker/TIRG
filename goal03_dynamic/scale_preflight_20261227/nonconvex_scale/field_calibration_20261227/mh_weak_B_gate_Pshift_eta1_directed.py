"""W_lin times FIRST η chaos of nonlinear P local mean shift.
Separate visible + hidden source modes before product formula; exact
pointwise Wf and eM moments from guarded coefficient computations.
"""
import json,math
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as F
from mpmath import iv
iv.dps=50;h=F(1,1000)
def I(x):
 q=F(x);return iv.mpf(q.numerator)/iv.mpf(q.denominator)
def read(f):return json.loads(Path(f).read_text(),parse_float=F)
def up(x):
 d=10**20;k=int(float(x.b)*d)+1
 while not bool(I(F(k,d)).a>=x.b):k+=1
 return F(k,d)
def zeros():return defaultdict(lambda:I(0))
def fac(d,e,r):return I(math.factorial(r)*math.comb(d,r)*math.comb(e,r))*iv.sqrt(I(F(math.factorial(d+e-2*r),math.factorial(d)*math.factorial(e))))
def mul(A,B):
 R=zeros()
 for (d,e,M),u in A.items():
  for (f,g,H),v in B.items():
   for r in range(min(d,f)+1):
    for t in range(min(e,g)+1):R[d+f-2*r,e+g-2*t,M+H]+=fac(d,f,r)*fac(e,g,t)*u*v
 return R
def wf(j):return {(r['visible'],r['hidden'],r['noise1']):iv.sqrt(I(r['variance_guarded']*(1+F(1,10**6))))for r in read(f'MH_WEAK_B_GATE_PSHIFT_ETA1_WF_{j}.json')['rows']}
def em(mode):return {(d,int(j)-d,0):iv.sqrt(I(v*(1+F(1,10**6))))for j,vs in read(f'MH_WEAK_B_GATE_PSHIFT_ETA1_EM_{mode}.json').items()for d,v in enumerate(vs)}
# a1 = F e(M-X/2) -h/2[QF eM+F eQM+F M Qe]
# b1 = -h/2 F M e; exact conditional covariance ≤ σ||Pi a1 + Q Pi b1||2.
# Each spatial term is bounded by contraction Pi, Q operator max=82,
# and averaging (translation invariance of W0 ensures each point norm equal).
parts=[(0,0,F(1)),(1,1,h/2),(0,2,h/2),(0,3,h/2),(0,1,82*h/2)]
rows=[];Z=zeros();sig=iv.sqrt(I(2*h))
for j,m,c in parts:
 R={k:v*I(c)*sig for k,v in mul(wf(j),em(m)).items()}
 rows.append(str(up(iv.sqrt(sum((v*v for v in R.values()),I(0))))))
 for k,v in R.items():Z[k]+=v
degrees=zeros()
for k,v in Z.items():degrees[sum(k)+1]+=v*v
result=dict(scope='Wlin times local mean-shift first-order eta1 only; upstream IEEE guarded WF and EM pointwise moment sums',parts_upper_fraction=rows,degree_upper_fraction={str(k):str(up(iv.sqrt(v)))for k,v in degrees.items()},L2_upper=float(up(iv.sqrt(sum(degrees.values(),I(0))))))
Path('MH_WEAK_B_GATE_PSHIFT_ETA1_DIRECTED.json').write_text(json.dumps(result,indent=2)+'\n');print(result)
