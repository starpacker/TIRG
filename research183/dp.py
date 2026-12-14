from fractions import Fraction as F
from math import comb,prod,factorial,isqrt
from itertools import product
from collections import defaultdict
from functools import lru_cache
M=[k for k in product(range(-3,4),repeat=3) if sum(x*x for x in k)<=9]
q=lambda p:1+9*sum(x*x for x in p)
unit=10**10
v={p:(10*unit+10*q(p)+12)//(10*q(p)+13) for p in M}
S=F(sum(v.values()),unit)
print('variance',float(S))
assert (3*S*S-F('7.8')*S+F('15.21'))/24<F('1.01')
con=[{(0,0,0):1}]
for j in range(4):
 out=defaultdict(int)
 for (i,k,m),w in con[-1].items():
  for (a,b,c),u in v.items():
   out[i+a,k+b,m+c]+=u*w
 con.append(out)
def cv(i,a):
 if i<=4:return F(con[i][a],unit**i)
 return F(max4,unit**4)*S**(i-4)
max4=max(con[4].values())
def rt(x):
 return F(isqrt(int(x*unit**2))+1,unit)
@lru_cache(None)
def row(d,a):
 val=sum(comb(d,i)**2*factorial(i)*prod(range(1,d-i,2))**2*S**(d-i)*cv(i,a) for i in range(1,d+1) if (i+d)%2==0)
 return rt(val)
def step(c,onlyB=False):
 out=defaultdict(F)
 for (d,e,b),w in c.items():
  if not onlyB and d*e>0:out[d+e-2,0,b]+=2*d*e*w
  for m,r in [(d,e),(e,d)]:
   if not m:continue
   out[m+1,r,b+1]+=81*m*w
   if onlyB:continue
   if m>2 or (m==2 and not r):out[m-2,r,b]+=123*m*(m-1)*w
   out[m,r,b]+=82*m*w
   out[m+2,r,b]+=F(m,6)*w
 return out
def norm(c,a):
 s=F(0)
 for (d,e,b),w in c.items():
  if b%2 or b==0:continue
  z=F(11,4)*row(d,a)*row(e,a) if e else F(5,3)*rt(prod(range(1,2*d,2))*S**d)
  s+=w*F(1,50)**b*z
 return s
c={(1,1,0):F(1)}
terms={}
for i in range(1,9):
 if i>=3:
  u=step(c,True)
  terms[i]=[norm(u,(1,j,0))/factorial(i) for j in range(3)]
  print(i,*map(float,terms[i]))
 c=step(c)

from pathlib import Path
ctx={}
exec((Path(__file__).resolve().parents[1]/'research182/series.py').read_text().split('c={(2,0)')[0],ctx)
expmin=ctx['expmin']
assert sum(F('1.01')**i/factorial(i) for i in range(20))+2*F('1.01')**20/factorial(20)<F(11,4)
T=F('.000018')
stop=880
assert stop/4-3-F(123,2)*F('.7')-3300*T>172
assert F(11,10000)*stop**2*T<16
c={(2,0):F(1)}
for i in range(9):c=ctx['step'](c)
rem=(3*3**16*ctx['norm'](c,2)+ctx['radial'](c)/expmin(86))/factorial(9)
print(float(rem),float(rem*T**7))
for j,tick in enumerate([6,14,18]):
 t=F(tick,10**6)
 lower=F(2*[66,94,57][j],2500)-sum(i*terms[i][j]*t**(i-2) for i in terms)-9*rem*t**7
 print(j,tick,float(lower))
 assert lower>F('.004')
