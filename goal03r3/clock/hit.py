"""Active-to-stopped replacement for a single four-step edge, scaled by h."""
from calendar_bound import *
from math import prod
from functools import lru_cache
sqrt=iv.sqrt
h=R('.001')
c=24*R('1e-7')*81*337
d=R('63.5')/c
r=1+c
w=2*h
dims=(6,12,24)
q=(10,19,46)
weights=tuple(R(x) for x in ('.25','.32','1.2'))
norm=R('1.15')
assert sqrt(1+R('.23')**2+R('.51')**2)<norm
@lru_cache(None)
def prob(j,cap):
 x=c18.probability(cap*64/j)
 # Hit is sign symmetric, so the most expensive event takes both Gaussian tails.
 z=seed(x)-5
 assert 2*cdf(z)>rr(x)
 u=grid_up(sqrt(2*rr(cap)))
 y=cdf(z-u)+cdf(z+u-3) if z+u-3<18*step else 2*cdf(z-u)
 return y
@lru_cache(None)
def H(p):
 return (R(prod(123+2*i for i in range(p)))/2**p)**(1/R(p))
def actual(n,cap):
 p=48
 m=H(2*p)*(norm*sqrt(R(65)))**(1/R(p))
 z=R(0)
 for j in range(1,n+5):
  u=prob(j,cap)
  t=m*u**(-1/R(p))
  for k in (n+1-j,n+5-j):
   if k<1:continue
   y=r**k*t+d*(r**k-1)
   z+=u*R('1.5')*c*r**(k-1)*(t+d)*sqrt(y)
 z+=2*u*t**R('1.5')
 return z*R('1.2')/(24*sqrt(R(prod(q)))*h)
def radial(d,p):
 return R(prod(d+2*j for j in range(p//2)))**(1/R(p))
def passive(n,cap,p=96):
 # L^p for each factor under R
 assert p%12==0
 X=[radial(d,p)/sqrt(R(t)) for d,t in zip(dims,q)]
 S=sqrt(24*H(p//4))
 G=[sqrt((d+p-2)*t+d*(p-1)*S/2) for d,t in zip(dims,q)]
 F0=[R('.04')*sqrt(R(d))*H(p) for d in dims]
 E=[h*(g+f)+sqrt(w*d) for g,f,d in zip(G,F0,dims)]
 factor=R(1)/(24*sqrt(R(2))*h)
 # Hölder from R: stoppage L^2, each factor p, event as stopped probability
 def cost(k):
  return factor*prob(k,cap)**(1-R(6)/p)*norm**(R(6)/p)
 wcost=2*sum(weights)*prod(X)*cost(n+4)
 y=R(0)
 for i in range(3):
  j,k=(i+1)%3,(i+2)%3
  y+=weights[i]*(X[j]*X[k]*E[i]+X[i]*(X[j]*E[k]+E[j]*X[k]+E[j]*E[k]))
 return wcost,sum(cost(n+k)*y for k in range(1,5))
def show(cap):
 totals=[]
 for n,lim in [(48,'8.66e-7'),(52,'3.537e-6'),(56,'1.251e-5'),(60,'3.903e-5')]:
  z=actual(n,cap)
  out=[(*passive(n,cap,p),p) for p in [48,60,72,84,96,108,120,144,180]]
  wcost,kcost,p=min(out,key=lambda v:float((v[0]+v[1]).b))
  result=z+wcost+kcost
  totals.append(result)
  if cap==F('2.24'):assert result<R(lim)
  print('n,cap,p,hit,active,stopped,drift,total',n,float(cap),p,*[float(t.b) for t in (prob(n+4,cap),z,wcost,kcost,result)],flush=True)
 print('equal-weight total',sum(totals)/4)
 if cap==F('2.24'):assert sum(totals)/4<R('1.4e-5')
if __name__=='__main__':
 show(F('2.24'))
