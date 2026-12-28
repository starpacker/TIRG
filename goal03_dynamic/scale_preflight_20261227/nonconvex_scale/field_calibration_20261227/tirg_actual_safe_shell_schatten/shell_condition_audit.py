import json
from fractions import Fraction as F
from decimal import Decimal
from pathlib import Path
from itertools import product
root=Path(__file__).resolve().parents[1]
p=root/'fn_field_static_calibration_jacobian/JACOBIAN_DIAGNOSTIC.json'
data=json.loads(p.read_text(),parse_float=Decimal)
rows=[]
for item in [{'R':3,'tag':'original_H0','center':[1]}]+data['rows']:
 R=item['R'];r=F(item['center'][0]);rtilde=r/R**2
 shells={}
 for ratio in [F(1,3),F(1,2),F(2,3)]:
  T=[s for k in product(range(-R,R+1),repeat=3) if ratio*R**2<=(s:=sum(j*j for j in k))<=R**2]
  c=(F(9*min(T))+r)/R**2;n=F(len(T),R**3)
  kp=(F(1,3)*7*n)/(2*c*c)
  shells[str(ratio)]={'c':str(c),'n':str(n),'k4_exact':str(kp),'k4_display':float(kp),'pass_arithmetic':c>0 and kp<1}
 rows.append({'R':R,'tag':item['tag'],'rtilde_exact':str(rtilde),'shells':shells})
out={'scope':'mathematical sufficient condition for true passive high conditional at static development centers only; no physical acquisition, no actual active gap, no final calibration','rows':rows}
print([(x['R'],x['tag'],[v['k4_display'] for v in x['shells'].values()]) for x in rows])
(Path(__file__).parent/'SHELL_CONDITION_AUDIT.json').write_text(json.dumps(out,indent=2)+'\n')
