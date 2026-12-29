# Exact integer counts by z-intervals, no physical simulation.
import json
from math import isqrt,pi,hypot,sqrt
sets={
 'pair_jk':[(0,0,0),(1,0,0),(1,2,0)],
 'A_triangle_order':[(0,0,0),(1,0,0),(2,2,0),(1,1,0)],
 'A_interleaved_order':[(0,0,0),(1,0,0),(0,-1,0),(1,1,0)]}
lim={'pair_jk':pi*(1+sqrt(5)+2)/2,'A_triangle_order':pi*(1+sqrt(5)+2*sqrt(2))/2,'A_interleaved_order':pi*(2+2*sqrt(2))/2}
out={}
for R in (16,32,64,128):
 data={}
 for name,S in sets.items():
  loss=0
  for x in range(-R,R+1):
   for y in range(-R,R+1):
    n=R*R-x*x-y*y
    if n<0:continue
    z=isqrt(n);lo=-z;hi=z
    for a,b,c in S:
     n2=R*R-(x+a)**2-(y+b)**2
     if n2<0:lo=1;hi=0;break
     zz=isqrt(n2);lo=max(lo,-zz-c);hi=min(hi,zz-c)
    loss+=2*z+1-max(0,hi-lo+1)
  data[name]={'loss':loss,'loss_over_R2':loss/R**2,'asymptotic_coefficient':lim[name]}
 out[str(R)]=data
print(json.dumps(out,indent=2))
