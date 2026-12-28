from fractions import Fraction as F
from pathlib import Path
from itertools import product
import json
root=Path(__file__).parent;out=[]
for label,r,mixlabel in [('base',F(1),'1'),('r2974',F('2.974'),'2974'),('rMATCH',F('2.9078145815721927'),'29078145815721927')]:
 for R in range(3,9):
  path=root/(f'R{R}_J2U.json' if label=='base' else f'R{R}_{label}_J2U.json')
  if not path.exists()or not path.stat().st_size:continue
  full=json.loads(path.read_text()); fL,fU=map(F,full['coefficient_interval']);mp=root/f'R{min(R,4)}_r{mixlabel}_J_D2_MIX.json';mL,mU=map(F,json.loads(mp.read_text())['coefficient_interval'])
  W=[p for p in product(range(-R,R+1),repeat=3)if sum(x*x for x in p)<=R*R];K=lambda p:9*sum(x*x for x in p)
  s_exact=sum((F(K(p))/(K(p)+r)**2 for p in W),F(0));s_mass=sum((1/(K(p)+r) for p in W if K(p)),F(0));s_kin=sum((F(1,K(p))for p in W if K(p)),F(0))
  vals={}
  for tag,s in [('exact_zero_transfer',s_exact),('mass_excludes_zero',s_mass),('leading_kinetic',s_kin)]:
   l,u=-4*s*mU,-4*s*mL; rr=(fL-u,fU-l)
   vals[tag]={'S':float(s),'local_interval':[str(l),str(u)],'local_decimal':[float(l),float(u)],'residual_interval':[str(rr[0]),str(rr[1])],'residual_decimal':list(map(float,rr))}
  out.append({'R':R,'r':str(r),'full_decimal':full['decimal_interval'],'full_interval':full['coefficient_interval'],'mixed_decimal':list(map(float,[mL,mU])),'schemes':vals})
print(json.dumps(out,indent=2))
