from fractions import Fraction as F
from math import comb,prod,factorial,isqrt
from itertools import product
from collections import defaultdict
M=[k for k in product(range(-3,4),repeat=3) if sum(x*x for x in k)<=9]
q=lambda p:1+9*sum(x*x for x in p)
ceil=10**10
v={p:(ceil+q(p)-1)//q(p) for p in M}
S=F(sum(v.values()),ceil)
con=[{(0,0,0):1}]
for j in range(5):
 out=defaultdict(int)
 for (i,k,m),w in con[-1].items():
  for (a,b,c),u in v.items():
   if j==4 and (i+a!=1 or m+c!=0 or k+b not in (0,1,2)):continue
   out[i+a,k+b,m+c]+=u*w
 con.append(out)
def row(d):
 val=sum(comb(d,i)**2*factorial(i)*prod(range(1,d-i,2))**2*S**(d-i)*F(con[i][a],ceil**i) for i in range(1,d+1) if (i+d)%2==0)
 return F(isqrt(int(val*ceil**2))+1,ceil)
for j in range(3):
 a=(1,j,0)
 x,y,z,u,w=[row(i) for i in range(1,6)]
 print(a,*[round(float(t),3) for t in (x,y,z,u,w)])
 # P=B^2 C*x +3BC*Y +2C*Z + BLY*x + LY*Y
 # C <=1/6; BC<=81/2; B^2 C<=2*81^2
 # LY: linear 164*81; quartic 27
 cost=2*81**2*w*x+3*F(81,2)*u*81*y+F(2,6)*z*2*81**2*z
 cost+=164*81*(2*81*z*x+81*y*y)+27*(4*81*w*x+81*u*y)
 print('third',float(2*9*cost/2500/6))
