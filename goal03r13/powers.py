"""Consequences at fixed drive: total power, shell ellipsoid and zero-mode budget."""
from couple import *
from math import isqrt
def up(y):
 return F(isqrt(int(y*10**24))+1,10**12)
def down(y):return up(y)-F(1,10**12)
def run():
 raw,z,_=force(r,b,tables())
 assert z[0]<F('.2125')**2 and z[1]<F('.3662')**2
 p,t,proj=check('13.2','.1')
 assert p<F('.581') and t<F('.931')
 s0=b*b+1/r
 v=sum(1/(i+r) for i in K.values() if i)
 C=sum(1/(i*(i+r)) for i in K.values() if i)
 A=sum(i/(i+r) for i in K.values())
 d0=(up(s0)+p)**2
 y=v+2*up(C)*t+t*t/9
 print('second moment upper x, nonzero',float(d0),float(y))
 R=s0+v+proj(2*up(s0)+p,2*up(C)+t/9)
 print('total power upper',float(R),'gradient bounds',float((down(A)-t)**2),float((up(A)+t)**2))
 rho=F('2.670105867352688')
 print('scalar price squared',float(30*(1+rho*F('1.2')**2)+5*(rho*d0-1)**2/2))
 for k in sorted(set(K.values())-{0}):
  n=list(K.values()).count(k)
  if k==81:n=6
  u=up(1/(k+r));w=up(t*t/(n*k))
  print('k, rms target and increment, second moment upper',k,float(u),float(w),float((u+w)**2))
 print('triad')
 for L in [(9,45,72),(18,18,72),(9,36,45),(9,18,45),(9,9,18)]:
  d=[F(sum(L)-2*i,50) for i in L]
  def bound(shift,lower):
   total=F()
   for i,j in zip(L,d):
    c=j-shift
    n=list(K.values()).count(i)
    if (c>0)==lower:
     val=1/(up(1/(i+r))+up(t*t/(n*i)))**2
    else:
     val=1+i+R/2+F('1.631')/(4*n)
    total+=c*val
   return total
  print(L,'direct lower',float(bound(F(0),True)),'centered upper',float(bound(F('.45'),False)))
if __name__=='__main__':run()
