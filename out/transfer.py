"""Independent finite horizon proof with d=190, event slabs, no imported envelope."""
from fractions import Fraction as Q
from math import factorial,isqrt
u=10**9
def root(z):return Q(isqrt(int(z*u*u))+1,u)
def up(z):return Q(-(-z*u//1),u)
assert sum(Q(1,factorial(j)) for j in range(12))>Q('2.71828')
assert sum(Q(1,factorial(j)) for j in range(12))+Q(2,factorial(12))<Q('2.71829')
def small(n):return Q('2.71828')**(-n)
def large(n):return Q('2.71829')**n
# 03R
x=Q('2.995732274')
assert sum(x**j/factorial(j) for j in range(40))>20
c=Q(5*9**4*24,10**7)
q=1+c/Q('.95')
print('03R',float(Q(123,2)*x*(q**64-1+q**65-q**49+48*(q-1)*q**64)))
for n in [64,128]:
 m=7*n//4
 def clock(d):
  z=0
  for k in range(n+1):
   a=up((Q('12.4')+root(Q('12.6'))*(root(z)+root(d)))**4/10**7)
   if k<n:z+=64*a/n
  return z,z+2*root(d*z)+64*a
 Z,T=clock(190)
 assert (root(Z)+root(190))**2<11000 and T<60000
 TV=(3*n+1)*small(190)
 points=[(38,143),(43,178),(50,245),(63,410),(93,1100),(190,60000)]
 for d,b in points:
  print(n,d,float(clock(d)[1]),b)
  assert clock(d)[1]<b
 S=2*(144+large(143))*TV
 # exact integral bound <= 2(a+exp(a)) TV by Lipschitz and integral
 for (d,b),(_,e) in zip(points,points[1:]):
  S+=2*(m+3)*small(d)*(e-b)
 # event probability upper 231e^-190, R0 endpoint <190
 tot=Q('10.24')*(2*190+62)*(1+Q('20.48')/n)**n
 S+=2*231*small(190)*(381+3*tot)
 print('same h cap',float(S))
 assert S<Q('1e-12')
