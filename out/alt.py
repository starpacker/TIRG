"""Separate decimal clock majorants. Slices use real endpoints rounded up, independent of finite.py."""
from decimal import Decimal as D,getcontext,ROUND_CEILING
getcontext().prec=48
getcontext().rounding=ROUND_CEILING
def sqrt(x):return D(x).sqrt().next_plus()
def times(d,n):
 L=D(0)
 for i in range(n+1):
  x=(D('12.4')+sqrt(7)*(sqrt(d)+sqrt(L)))**4/10**7
  if i<n:L+=D(64)/n*x
 return (sqrt(L)+sqrt(d))**2,L+2*sqrt(L*d)+64*x
def e(x):return D(x).exp().next_plus()
for n in [64,128]:
 assert times(150,n)[0]<650-D('61.5')*D('3.36')
 assert times(44,n)[1]<65
 upper=D('2e-70');last=D(65)
 for i in range(44,200):
  t=times(i+1,n)[1].to_integral_value(rounding=ROUND_CEILING)
  upper+=(t-last)*e(-i)*227
  assert t>=last
  last=t
 # exp(s) sum for j=0 half weight
 cut=(D('511.25')+sum(e(D(i)/2)/2 for i in range(205)))*257*e(-150)
 print(n,times(150,n)[0],times(44,n)[1],cut,upper,upper+cut+e(-37)+e(-102))
 assert upper+cut+e(-37)+e(-102)<D('5e-16')
