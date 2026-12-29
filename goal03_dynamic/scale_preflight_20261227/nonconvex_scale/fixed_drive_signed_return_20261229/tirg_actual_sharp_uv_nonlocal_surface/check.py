# exact integer geometric counts, fast slicing in one coordinate; no physical data.
from math import isqrt,sqrt,pi
import json
shifts=[(1,0,0),(1,1,0),(1,2,0),(2,2,0)]
out={}
for R in (8,16,32,64,128):
 data={}
 for a,b,c in shifts:
  lost=0
  for x in range(-R,R+1):
   for y in range(-R,R+1):
    n=R*R-x*x-y*y
    if n<0:continue
    z=isqrt(n);nn=R*R-(x+a)**2-(y+b)**2
    if nn<0:lost+=2*z+1;continue
    zz=isqrt(nn)
    lo=max(-z,-zz-c);hi=min(z,zz-c)
    lost+=2*z+1-max(0,hi-lo+1)
  data[str((a,b,c))]={'lost':lost,'normalized_loss':lost/(R*R),'limit':pi*sqrt(a*a+b*b+c*c),'scaled_error':(lost-pi*R*R*sqrt(a*a+b*b+c*c))/R}
 out[str(R)]=data
print(json.dumps(out,indent=2))
