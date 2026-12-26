"""Exact rational c_delta enclosure giving odd pure-Wick conservative increment."""
from fractions import Fraction as F
from itertools import product
import json
K=[9*sum(i*i for i in z)for z in product(range(-3,4),repeat=3)if sum(i*i for i in z)<=9]
q0=F('2.974');b=F('.824');v=sum(1/(q0+k)for k in K)
target=(1+v/2)*b+b**3/6
rows=[]
for delta in map(F,['.001','.005','.01','.025','.05','.1']):
 lo=F();hi=b
 def f(c):return (1+delta+v/2)*c+c**3/6-target
 for _ in range(100):
  x=(lo+hi)/2
  if f(x)>0:hi=x
  else:lo=x
 assert f(lo)<=0<=f(hi)
 lamlo=delta+(lo*lo-b*b)/2;lamhi=delta+(hi*hi-b*b)/2
 rows.append(dict(delta=str(delta),c_interval=[str(lo),str(hi)],cprime_secant=[float((lo-b)/delta),float((hi-b)/delta)],even_gradient_coefficient=[float(lamlo),float(lamhi)],odd_quadratic_Wick_gradient_coefficient=[float((lo-b)/2),float((hi-b)/2)]))
print(json.dumps(rows,indent=2));open('finite_gauge_map.json','w').write(json.dumps(dict(scope='conservative finite mass plus hidden zero translation exact root, comparison price not yet paid',rows=rows),indent=2)+'\n')
