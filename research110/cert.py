# Stored binary64 Chebyshev coefficients interpreted exactly.
from pathlib import Path
from functools import lru_cache
from math import factorial, comb
from fractions import Fraction as F
from mpmath import mp,iv
import numpy as np
mp.dps=60
iv.dps=50
Q=1<<110
def R(f):
 f=F(f)
 return iv.mpf(f.numerator)/f.denominator
def leg(x):
 a,b=1,x
 for j in range(2,13):a,b=b,((2*j-1)*x*b-(j-1)*a)/j
 return b,a
nodes=[]
for z in mp.gauss_quadrature(12,'legendre')[0]:
 t=int(z*Q)
 l=F(t-2,Q);u=F(t+2,Q)
 assert leg(l)[0]*leg(u)[0]<0 and (not nodes or l>prev)
 prev=u
 x=iv.mpf([R(l).a,R(u).b])
 w=2*(1-x*x)/(12*leg(x)[1])**2
 assert w>0
 nodes.append((t,x,w))
norm=iv.sqrt(2/iv.pi)*2**61*factorial(61)/factorial(122)
assert norm*122**61*iv.exp(-61)<1
assert 2**(-iv.mpf(0)+R(F(123,2)))*iv.exp(-144)<R('1e-43')
@lru_cache(None)
def grid(a,b):
 c=(a+b)//2;d=(b-a)//2
 ans=[]
 for t,x,w in nodes:
  r=(c+d*x)/Q
  wt=d*w*norm*r**122*iv.exp(-r*r/2)
  k=int(wt.a)
  assert wt>=k-1 and wt<=k+(1<<32)
  ans.append(((c+d*t//Q)//12-Q,k))
 return ans
def poly(row,x):
 a=Q;b=x
 s=row[0]+row[1]*x//Q
 for v in row[2:]:
  a,b=b,2*b*x//Q-a
  s+=v*b//Q
 return s
def loss(x):
 # x in [-2,0]
 a=x//16
 y=Q
 for k in range(22,0,-1):y=Q+a*y//(k*Q)
 for _ in range(4):y=y*y//Q
 return Q-y
def integrate(co):
 row=[int(F(float(v))*Q) for v in co]
 assert sum(abs(v) for v in row)<2*Q
 assert sum(abs(row[i])*i*i for i in range(7))<6*Q
 val=err=0
 todo=[(j*Q//8,(j+1)*Q//8) for j in range(192)]
 while todo:
  a,b=todo.pop()
  c=(a+b)//2
  y=poly(row,c//12-Q)
  gap=(b-a)//4+(1<<22)
  if y>gap:continue
  if y>=-gap:
   if b-a>Q>>26:
    todo.extend(((a,c),(c,b)))
   else:err+=(b-a)*(abs(y)+gap)
   continue
  val+=sum(w*loss(poly(row,x)) for x,w in grid(a,b))
 assert err*10**12<Q**2
 return F(val,Q**2),F(err,Q**2)
if __name__=='__main__':
 data=np.loadtxt(Path(__file__).with_name('radial.txt'))
 for i,r in enumerate(data):
  for j in range(2):
   v,e=integrate(r[2+7*j:9+7*j])
   diff=abs(v-F(float(r[j])))
   assert diff+e<F('2e-12')
   print(i,j,float(v),float(e),float(diff),flush=True)
