"""Rational lower bound on centered stationary L2 density cost for the single sign."""
from fractions import Fraction as R
from itertools import product
K={p:9*sum(x*x for x in p) for p in product(range(-3,4),repeat=3) if sum(x*x for x in p)<=9}
l=R('2.6701');u=R('2.6702');g=R('.02')
def fixed(x):return 1+sum(1/(x+k) for k in K.values())/2-x
assert fixed(l)>0>fixed(u)
mean=g*sum(k/(u+k) for k in K.values())
s=sum(1/((l+i)*(l+j)*(l+K[r])) for a,i in K.items() for b,j in K.items()
      if (r:=tuple(-x-y for x,y in zip(a,b))) in K)
v=u+s/6+2*g*g*sum((k/(k+l))**2 for k in K.values())
print('E_gamma b0 lower, Var upper, centered L2 lower',float(mean),float(v),float(mean**2/v)**.5)
assert mean**2>R('1.36')**2*v
