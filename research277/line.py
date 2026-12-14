from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import math,numpy as np,json
here=Path(__file__).parent
X=np.load(here.parent/'research051/dev.npy')
K={p:9*sum(x*x for x in p) for p in product(range(-3,4),repeat=3) if sum(x*x for x in p)<=9}
def field(x):
 def val(p):
  if p[2]<0 or (p[2]==0 and (p[1]<0 or p[1]==0 and p[0]<0)):
   a,b=val(tuple(-i for i in p));return a,-b
  z=x[p]
  return Q(float(z.real)),Q(float(z.imag))
 return {p:val(p) for p in K}
def scale(x,c):
 return {p:(a*c,b*c) for p,(a,b) in x.items()}
def add(x,y):
 return {p:(a+y[p][0],b+y[p][1]) for p,(a,b) in x.items()}
def dot(x,y,k=None):
 return sum(a*y[p][0]+b*y[p][1] for p,(a,b) in x.items() if k is None or K[p]==k)
def den(x):
 d=math.lcm(*(t.denominator for a in x.values() for t in a))
 return d, {p:(int(d*a),int(d*b)) for p,(a,b) in x.items()}
def sq(x,grad=False):
 d,z=den(x);out={}
 for (i,j,k),(a,b) in z.items():
  for (r,s,t),(c,e) in z.items():
   p=i+r,j+s,k+t
   if grad and p not in K:continue
   u,v=out.get(p,(0,0))
   m=-9*(i*r+j*s+k*t) if grad else 1
   out[p]=u+m*(a*c-b*e),v+m*(a*e+b*c)
 return d*d,out
def force(x):
 d,z=den(x);d2,z2=sq(x)
 out={}
 for (i,j,k),(r,s) in z.items():
  a=b=0
  for (l,m,n),(c,e) in z.items():
   u,v=z2[i-l,j-m,k-n]
   a+=u*c-v*e;b+=u*e+v*c
  h=(1+K[i,j,k])*d2*6
  out[i,j,k]=Q(a+r*h,6*d*d2),Q(b+s*h,6*d*d2)
 return out
def tab(x,y0):
 d,z=sq(x,True);F=scale(z,Q(1,d))
 G=force(x);mu=add(x,scale(G,Q(-1,1000)))
 v={p:tuple(t*(1+K[p])**2 for t in x[p]) for p in K}
 y={p:tuple(t*round(math.sqrt(1+K[p]))*Q(1,22) for t in y0[p]) for p in K}
 V=dot(v,v)
 y=add(y,scale(v,-dot(v,y)/V))
 assert dot(v,y)==0
 ff=dot(F,F)
 data=[]
 for i in range(-3,4):
  step=add(y,scale(v,i))
  Y=add(mu,step)
  diff=add(Y,scale(x,-1))
  D,C=sq(diff)
  W,T=sq(add(Y,x))
  # integral (Y-X)^3 (Y+X) = integral (Y-X)^2 (Y^2-X^2)
  E,U=sq(Y);H,Z=sq(x)
  avg=sum(a*(U[p][0]*H-Z[p][0]*E)+b*(U[p][1]*H-Z[p][1]*E) for p,(a,b) in C.items())
  gy=force(Y)
  B=(dot(gy,gy)-dot(G,G))/4000-Q(avg,24*D*E*H)
  dp=(dot(Y,Y,45)-dot(x,x,45))/24
  data.append([B,dp,dot(F,step)/100])
 return [V,ff,data]
if __name__=='__main__':
 (here/'line.json').write_text(json.dumps([tab(field(X[j]),field(X[j+1])) for j in [0,2,4]],default=str))
