"""Exterior and rate estimates using only rational arithmetic."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
r=F('2.670105867352688')
counts=Counter(9*sum(i*i for i in a) for a in product(range(-3,4),repeat=3) if 0<sum(i*i for i in a)<=9)
assert sum(counts.values())==122
C=r/2+1-F('61.5')*(r-1)
A=r*(r-1)/2+F('30.75')
assert F('20.125')**2>405
L=(F('.008')*F('20.125')+r/300)**2*(81/(81+r))**2
B=r/100*sum(n*k/(k+r) for k,n in counts.items())
def coeff(k):return A+(r-1)*k/2
def budget(x,a,d):
 h=F(1,4)-L/d
 assert h>0
 b=max(coeff(k)-a*(k+r)**2/4 for k in counts)+F('.001')
 z=F()
 for k,n in counts.items():
  q=r+k
  def enough(v):return q*v-v*v/a>=coeff(k)-b
  lo=-10**8;hi=int(a*q*500000)
  assert enough(F(hi,10**6)) and not enough(F(lo,10**6))
  while hi>lo+1:
   m=(hi+lo)//2
   if enough(F(m,10**6)):hi=m
   else:lo=m
  z+=n*F(hi,10**6)
 # Simultaneous envelope for |x'|<=x, x<=3.
 assert 0<=x<=3
 # Joint variance bound including the mixed term.
 # complete the square first. Also maximize over x squared.
 J=r/12+9*h/4
 R=r/6+3*h/2
 assert b>R*x*x
 f=lambda u:C+B*x+z+(A-r*r/4)*u-r*u*u/12+(b-R*u)**2/(4*J)
 l=A-r*r/4-R*b/(2*J)
 m=r/12-R*R/(4*J)
 return max(f(F(0)),f(x*x),f(max(0,min(x*x,l/(2*m)))) if m>0 else f(x*x))
def exterior():
 # For |x|=s>=14. Cost dD absorbs the dev Hessian representation.
 d=F('.5')
 h=F(1,4)-L/d
 assert h>0 and F('1.414')**2<2 and F('.828')**2>F('.68')
 s=F(14)
 D=r/6+F('2.25')*h*F('.68')
 assert D*s*s>coeff(81) and 2*D*s>0
 # H+I <= C+B*s+(A-r^2/4)s^2-r*s^4/12 - .5D
 # U >= 2.15 - 2.31 s - .716 s² - .036 s³ - .052 s⁴
 from math import comb
 poly=[F('2.15')-C,-F('2.31')-B,-F('.716')-A+r*r/4,-F('.036'),r/12-F('.052')]
 vals=[sum(comb(i,j)*poly[i]*s**(i-j) for i in range(j,5)) for j in range(5)]
 assert min(vals)>0 and C+B*s+(A-r*r/4)*s*s-r*s**4/12<0 and r*s*s/6>A-r*r/4+B/(2*s)
 print('drive square price',float(L),'exterior Y power margin',float(D*s*s-coeff(81)))
 print('exterior U minus majorant Taylor at 14',*[float(z) for z in vals])
if __name__=='__main__':
 exterior()
 for delta in (35,45,55,60,70):
  for x in [0,1,2,3]:
   v,j=min((budget(F(x),F(j,100),F(delta-j,100)),j) for j in range(10,delta-11))
   print('delta, radius, a, C, rate zero',delta/100,x,j/100,float(v),float(v*100/(100-delta)))
   if delta==60:assert v<530
   if delta==35 and x==3:assert v<723
