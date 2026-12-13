import numpy as np
from scipy.integrate import quad
from scipy.stats import norm
from math import exp,sqrt
for h in [.001,.0005]:
 for k,x,f in [(82,0,0),(10,4,3),(82,1.2,-20),(82,2,-82),(1,15,18),(82,4,0)]:
  m=x-h*(k*x-f)
  a=lambda y:h*k*k*(x*x-y*y)/4
  A=lambda z:exp(min(a(m+sqrt(2*h)*z),0))
  c=h*h*k*k/2;b=a(m)
  low=.5*exp(-max(0,-b)-c)
  ref=quad(lambda z:norm.pdf(z)*A(z),-14,14,points=[v for v in [(x-m)/sqrt(2*h),(-x-m)/sqrt(2*h)] if abs(v)<14])[0]
  p=1+h*h*k*k
  exact=norm.cdf((x-m)/sqrt(2*h))-norm.cdf((-x-m)/sqrt(2*h))+exp(h*k*k*(x*x-m*m/p)/4)/sqrt(p)*(norm.cdf((-x-m/p)*sqrt(p/(2*h)))+norm.sf((x-m/p)*sqrt(p/(2*h))))
  print(h,k,x,f,low,ref,exact)
  assert abs(ref-exact)<1e-9 and ref>=low
  for z in [-1,0,1.2,3]:
   assert abs((a(m+sqrt(2*h)*z)+a(m-sqrt(2*h)*z))/2-b+c*z*z)<1e-12
