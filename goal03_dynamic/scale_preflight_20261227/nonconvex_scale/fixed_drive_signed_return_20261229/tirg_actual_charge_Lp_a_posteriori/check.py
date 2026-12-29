from itertools import product
from fractions import Fraction as Q
import json
K=[k for k in product(range(-3,4),repeat=3)if sum(x*x for x in k)<=9]
assert len(K)==123
charges=[(1,2,0),(-1,-2,0)]
rows=[]
for q in charges:
 vals=[]
 for k in K:
  r=tuple(q[i]-k[i]for i in range(3))
  # even scalar, allowing constant if remaining charge zero
  gap=0 if not any(r) else 9*sum(map(abs,r))+2*max(1,(max(map(abs,r))+1)//2)
  val=1+9*sum(x*x for x in k)+gap
  vals.append((val,k,r,gap))
 lower=min(x[0]for x in vals)
 assert lower==30
 for p in [2,3,4,6,8,10]:
  rho=Q(4*(p-1),p*p)
  # Hess U >= I allows improvement beyond rho times sector floor.
  lam=1+rho*(lower-1)
  rows.append({'charge':q,'p':p,'scalar_sector_floor':lower,'minimizing_modes':[x[1]for x in vals if x[0]==lower],'rho':str(rho),'one_form_decay_floor':str(lam),'value':float(lam),'integrated_two_equal_rate_fee':float(1/(2*lam))})
print(json.dumps({'scope':'actual passive R3 charge energy; no physical integration or propagated residual calculation','mode_count':len(K),'rows':rows},indent=2))
