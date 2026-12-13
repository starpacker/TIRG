from math import exp,sqrt,pi
from scipy.integrate import quad
# 1D passive MALA for quadratic energy k*x^2/2, drift perturbation b
def test(k,h,x):
 t=sqrt(2*h)
 def vals(z):
  y=(1-h*k)*x+t*z
  a=h*k*k*(x*x-y*y)/4
  r=exp(min(0,a))
  rev=x-y+h*k*y
  der=-h*k*k*y/2 if a<0 else 0
  return [(r*rev+(1-r)*t*z)/2, h*r*(k*(x+y)/2-2*der),h*r*k*(x+y)/2]
 lim=[((s-1)+h*k)*x/t for s in [-1,1]]
 def val(i):
  return quad(lambda z:exp(-z*z/2)/sqrt(2*pi)*vals(z)[i],-13,13,points=[p for p in lim if -13<p<13],epsabs=1e-14)[0]
 a,b,c=map(val,range(3));assert abs(a-b)<1e-11
 return a,b,c
for k,h in [(1,.001),(82,.001),(82,.0005),(1,.75)]:
 for z in [0,.1,1,2,4]:
  a,b,c=test(k,h,z/sqrt(k)); print(k,h,z,a,b,a-c)
