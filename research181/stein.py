from itertools import product
from fractions import Fraction as F
import math
M=[k for k in product(range(-3,4),repeat=3) if sum(x*x for x in k)<=9]
dot=lambda a,b:9*sum(x*y for x,y in zip(a,b))
q=lambda a:1+dot(a,a)
sub=lambda a,b:tuple(x-y for x,y in zip(a,b))
for j in range(3):
 a=(1,j,0)
 r=F(0);t=F(0);lo=F(0);hi=F(0)
 for p in M:
  b=sub(a,p)
  if b not in M:continue
  coef=-4*dot(p,b)*dot(a,p)
  x,y=sorted([F(coef,q(p)),F(coef,q(p)+F('1.685'))])
  lo+=x;hi+=y
 for p,u in product(M,repeat=2):
  v=sub(sub(a,p),u)
  if v not in M:continue
  def term(x,y,z):
   d=sub(a,x)
   return 4*dot(x,d)*dot(y,z) if d in M else 0
  w=term(p,u,v)+term(u,v,p)+term(v,p,u)
  h=F(1,q(p)*q(u)*q(v))
  r+=h;t+=h*w*w
 c=F('1.685')**2/q(a)+r/2
 z=max(lo**2,hi**2)/q(a)+t/2
 print(a,float(lo/q(a)),float(hi/q(a)),float(c)**.5,float(z)**.5,(float(lo)-math.sqrt(float(c*z)))/q(a))
 y=F(0);w=F(0);bnd=F(0)
 for p in M:
  b=sub(a,p)
  if b not in M:continue
  f=F(4*dot(p,b)**2,q(p)*q(b))
  y+=f
  w+=f*q(p)/(q(p)+F('1.685'))
  bnd+=f/q(b)
 Y=w*w/(2*y+F('6.252')*bnd)
 print('Y2',float(Y),'combined',float(Y)+(float(lo)-math.sqrt(float(c*z)))/q(a))
 lower=[66,94,57][j]
 assert lo+q(a)*(Y-lower)>0 and (lo+q(a)*(Y-lower))**2>c*z
 assert sum(F(1,q(x)) for x in M)<F('4.168')
