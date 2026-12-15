"""Parity-resolved stationary density lower bound by a two-test polynomial."""
from fractions import Fraction as F
from itertools import product
K={i:9*sum(x*x for x in i) for i in product(range(-3,4),repeat=3) if sum(x*x for x in i)<=9}
a=F('2.6701');d=F('2.6702');g=F('.02');b=F('.855')
def mass(x):return 1+sum(1/(x+i) for i in K.values())/2-x
def force(x):return g*sum(i/(x+i) for i in K.values())
assert mass(a)>0>mass(d)
s=sum(1/((a+i)*(a+j)*(a+K[r])) for u,i in K.items() for v,j in K.items()
 if (r:=tuple(-x-y for x,y in zip(u,v))) in K)/6
# G0 = q x0 + C, C=:X^3:_0/6
e=s/a+sum(1/(a+k)**2 for k in K.values())/(2*a*a)
e+=2*sum((max(abs(b*g*k-1/(2*q)) for q in (a,d))/(a+k)+int(k==0))**2 for k in K.values())
o=max(abs(force(q)-b*z) for q in (a,d) for z in (a,d))**2/a
o+=b*b*s+2*g*g*sum((k/(a+k))**2 for k in K.values())/a
o-=2*b*g/d*sum(k/(d+k)**2 for k in K.values())
print('even mean lower / variance upper / odd second upper',float(b*force(d)),float(e),float(o))
assert b*force(d)>F('1.95') and e<F('1.539')**2 and o<F('.199')**2
assert 1+F('1.07')**2<F('1.465')**2
assert F('1.07')*F('1.539')+F('1.465')*F('.199')<F('1.95')
print('||even f-1||_2 > 1.07')
# Density of the passive equilibrium vs the Gaussian Wick reference
from collections import defaultdict
from math import factorial
C=defaultdict(F)
for i,h in K.items():
 for j,k in K.items():C[tuple(x+y for x,y in zip(i,j))]+=1/((a+h)*(a+k))
var=sum(t*t for t in C.values())/24
w=(d-1)**2
# finite rational Taylor bound
t=2*w
ex=sum(t**j/factorial(j) for j in range(31))+2*t**31/factorial(31)
pi2=1+(ex-1-t)*var/w**2
assert pi2<F('1.41')**2
# E_pi X^2<=sum 1/Q by strong convexity
r=sum(1/F(1+k) for k in K.values())
pimu=b*g*sum(k/(1+k+r/2) for k in K.values())
diff=(pimu-F('1.41')*F('.199'))/(F('1.539')+F('.199'))
print('H4 variance, L2(pi)^2 upper, passive test, lower on even density difference',*map(float,[var,pi2,pimu,diff]))
assert diff>F('.95')
