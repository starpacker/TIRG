"""Deterministic exact lattice double count; no model integrator/data."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from pathlib import Path
import json, numpy as np
from math import sqrt, pi
A=[(0,0,0),(1,1,0),(1,2,0)]
CASES=[('full_nonnegative_zero',F(0),F(0)),('full_nonnegative_one',F(1),F(0)),('safe_negative_three',F(-3),F(2,3))]
# Both high thresholds use squared fraction. For negative mass low l is deliberately excluded.
def calculate(R):
 modes=np.array([p for p in product(range(-R,R+1),repeat=3)if sum(x*x for x in p)<=R*R],dtype=np.int64)
 ks=np.einsum('ij,ij->i',modes,modes);T=modes[3*ks>=2*R*R]
 rep={tuple(sorted(map(abs,t)))for t in T};shells={}
 for t in rep:
  dis=modes-np.array(t);mask=np.einsum('ij,ij->i',dis,dis)>R*R
  shells[t]=Counter(map(int,ks[mask]));assert 0 not in shells[t]
 out=[]
 for name,rho,beta2 in CASES:
  r=rho*R*R;M={}
  for t,c in shells.items():
   vals=[(k,n)for k,n in c.items()if F(k)>=beta2*R*R];assert all(9*k+r>0 for k,n in vals)
   M[t]=sum((F(n)/(9*k+r)for k,n in vals),F())
  vals=[]
  for a in A:
   count=Counter()
   for t in T:
    d=t-np.array(a);k=int(d@d)
    if k<=R*R:count[(tuple(sorted(map(abs,t))),k)]+=1
   if not all(9*k+r>0 for _,k in count):break
   vals.append(sum((n*M[t]/(9*k+r) for (t,k),n in count.items()),F()))
  if len(vals)!=3:
   out.append({"case":name,"status":"unsafe shifted high denominator at this R; no evaluation"});continue
  d=vals[1]-vals[2]
  out.append({'case':name,'rho':str(rho),'safe_l_fraction_sq':str(beta2),'D0':str(vals[0]),'Db':str(vals[1]),'Dc':str(vals[2]),'Db_minus_Dc_over_R':float(d/R),'exact_diff_over_R':str(d/R)})
 return {'R':R,'Nt':len(T),'orbit_reps':len(rep),'cases':out}
out=[calculate(R)for R in [8,12,16]]
for row in out:print(row['R'],[(z['case'],z.get('Db_minus_Dc_over_R',z.get('status')))for z in row['cases']])
(Path(__file__).parent/'MISSING_SURFACE.json').write_text(json.dumps(out,indent=2)+'\n')
