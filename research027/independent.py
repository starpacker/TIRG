from survey import movie
from fractions import Fraction as Q
from math import comb
import numpy as np
# Independently use Taylor boxes centered in (x,v), with x and y moving together.
def proof(a,x=Q(0),v=Q(0),u=Q(3),w=Q(9,20),depth=0):
 C={}
 for (i,j),b in np.ndenumerate(a):
  if not b:continue
  for r in range(i+1):
   p=Q(b)*comb(i,r)*x**(i-r)
   for k in range(j+1):
    z=p*comb(j,k)*(x+v)**(j-k)
    for t in range(k+1):
     key=r+k-t,t
     C[key]=C.get(key,0)+z*comb(k,t)
 val=C.pop((0,0))
 err=sum(abs(b)*u**i*w**j for (i,j),b in C.items())
 if val+err<-Q(1,1000):return 1
 assert depth<20
 weights=[sum(abs(b)*u**i*w**j for (i,j),b in C.items() if (i,j)[k]) for k in range(2)]
 if weights[0]>weights[1]:return sum(proof(a,x+t*u/2,v,u/2,w,depth+1) for t in [-1,1])
 return sum(proof(a,x,v+t*w/2,u,w/2,depth+1) for t in [-1,1])
for k in range(8):
 z=movie(k)
 print(k,[proof(a) for a in z['A'][~z['take']]],flush=True)
