from fractions import Fraction as F
import json
a2=F('0.0972')
rows=[]
for b,t,cap in [('0.19','.234','1'),('.2','.234','.86'),('.25','.234','.662'),('.6','.234','.505'),('.25','.334','.8'),('.2','.244','.93')]:
 b,t,cap=map(F,(b,t,cap))
 rho2=4*a2*(6-F(3,2)*b*b)/(9-t/(b*b))
 assert 0<rho2<cap*cap
 rows.append(dict(beta=str(b),effective_t=str(t),rho_squared=str(rho2),strict_rho_upper=str(cap)))
print(json.dumps(rows,indent=2))
