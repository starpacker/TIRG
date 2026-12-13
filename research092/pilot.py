from math import *
from scipy.integrate import quad
a=6195;b=.243
def C(p):
 return a/(1+sqrt(1-p*p*b))**2 # check
# use sup of p sqrt(I(A+bI))-I = A p^2/(2*(1+sqrt(1-p^2 b)))
# LSI yields log positive via threshold I=A p^2/(1-p^2 b)
def pos(p):return (p-1)*a*p*p/(2*(1-b*p*p))
def neg(p,x=1.3):
 return p*(pos(x)/(x-1)+quad(lambda t:a/(2*(1-b*t*t)), -p,1)[0])
for delta in [.05,.08,.1,.125]:
 opts=[]
 for j in range(210,700):
  p=j/100;q=p/(p-1);r=(1+delta)*q;u=p*delta
  k=(1+p*delta)*q
  if max(k,r,u)**2*b>=1:continue
  flow=.016*(p-1)/p**2*a*k*k/(2*(1+sqrt(1-k*k*b)))
  s=pos(r)/q+neg(u,1.001)/p+flow
  opts.append((s,p,pos(r)/q,neg(u,1.001)/p,flow))
 print(delta,min(opts))


