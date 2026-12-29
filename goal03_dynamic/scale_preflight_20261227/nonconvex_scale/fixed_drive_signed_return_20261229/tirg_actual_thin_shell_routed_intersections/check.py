from math import isqrt, sqrt,pi
import numpy as np,json
sets={'single':[(0,0,0)],'pair':[(0,0,0),(1,0,0),(1,2,0)],'triangle':[(0,0,0),(1,0,0),(2,2,0),(1,1,0)],'parallelogram':[(0,0,0),(1,0,0),(0,-1,0),(1,1,0)]}
w=3
# exact integer z enumeration in each xy column using set intersection, nominal quadrature separate
out={}
for R in (16,32,64,128):
 data={}
 for name,S in sets.items():
  count=0
  for x in range(-R,R+1):
   for y in range(-R,R+1):
    n=R*R-x*x-y*y
    if n<0:continue
    zmax=isqrt(n)
    lo=-zmax;hi=zmax
    intervals=[]
    for a,b,c in S:
     n1=R*R-(x+a)**2-(y+b)**2
     if n1<0:lo=1;hi=0;break
     h=isqrt(n1);lo=max(lo,-h-c);hi=min(hi,h-c)
     # remove |x+s| strictly smaller than R-w, integer squared criterion.
     n0=(R-w)**2-1-(x+a)**2-(y+b)**2
     if n0>=0:
      h0=isqrt(n0);intervals.append((-h0-c,h0-c))
    if hi<lo:continue
    total=hi-lo+1
    # clipped union of inner violations
    inter=sorted((max(a,lo),min(b,hi))for a,b in intervals if min(b,hi)>=max(a,lo))
    rem=0;end=lo-1
    for a,b in inter:
     rem+=max(0,b-max(a,end+1)+1);end=max(end,b)
    count+=total-rem
  data[name]={'exact_count':count,'normalized':count/R**2}
 out[str(R)]=data
# uniform sphere product quadrature for display only
u,wu=np.polynomial.legendre.leggauss(240);phi=np.arange(720)*2*pi/720
om=np.stack(np.broadcast_arrays(np.sqrt(1-u[:,None]**2)*np.cos(phi),np.sqrt(1-u[:,None]**2)*np.sin(phi),u[:,None]+0*phi),axis=-1)
q={}
for name,S in sets.items():
 z=om@np.array(S).T
 q[name]=float(np.sum(np.maximum(0,w-z.max(-1)+z.min(-1))*wu[:,None])*2*pi/len(phi))
print(json.dumps({'width':w,'exact':out,'nominal_integral':q},indent=2))
