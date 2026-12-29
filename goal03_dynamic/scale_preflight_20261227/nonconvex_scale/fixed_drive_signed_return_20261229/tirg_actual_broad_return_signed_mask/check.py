# Exact lattice mask cardinalities only. No simulation, no physical moments.
from math import isqrt
from itertools import product
import json
out=[]
for R in [16,24,32,48,64,96,128,192]:
 O=[]
 for x,y in product(range(-R,R+1),repeat=2):
  u=x*x+y*y
  if u>R*R:continue
  hi=isqrt(R*R-u)
  lo=isqrt(max(0,(R-1)**2-u))
  # R-1 <= radius <=R inclusive
  while lo*lo+u<(R-1)**2:lo+=1
  for z in range(lo,hi+1):
   O.append((x,y,z))
   if z:O.append((x,y,-z))
 for q in [(1,0,0),(0,1,0),(1,1,0)]:
  def inside(p):
   r2=sum(x*x for x in p)
   return 36*R*R<=100*r2<=81*R*R
  yes=changed=sg=0
  for x,y,z in O:
   p=(x-R,y,z)
   a=inside(p);b=inside(tuple(p[i]-q[i]for i in range(3)))
   yes+=a;changed+=a!=b;sg+=int(a)-int(b)
  out.append({'R':R,'outer_count':len(O),'shift_transfer':(R,0,0),'external_q':q,'broad_overlap':yes,'abs_mask_difference':changed,'signed_mask_difference':sg,'broad_over_R2':yes/R**2,'changed_over_R':changed/R})
print(json.dumps({'scope':'deterministic exact integer mask counts; not actual density or source coefficient','rows':out},indent=2))
