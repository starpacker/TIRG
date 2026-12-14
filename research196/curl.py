from fractions import Fraction as R
from itertools import product
K={p:1+9*sum(i*i for i in p) for p in product(range(-3,4),repeat=3) if sum(i*i for i in p)<=9}
s=R()
for i,u in K.items():
 for j,v in K.items():
  k=tuple(-a-b for a,b in zip(i,j))
  if k not in K:continue
  w=K[k]
  # nonlinear Hessian via Cauchy fourth moments
  d=2*(u-v)
  l=1/(w+R('1.685'))
  cost=1+(u+v)*l+R('12.51')/w
  b=d*l/cost
  assert 2*b*d>=(u+v)*b*b
  s+=b*b*cost/2
print(float(s))
assert s>R('2478.52')
assert sum(R(1,w) for w in K.values())<R('4.168')
total=R()
for j,v in K.items():
 cross=lo=hi=R()
 for i,u in K.items():
  k=tuple(-a-b for a,b in zip(i,j))
  if k not in K:continue
  w=K[k]
  d=2*(u-v)
  l=1/(w+R('1.685'))
  b=d*l/(1+(u+v)*l+R('4.168')/w)
  assert 2*b*d>=(u+v)*b*b
  total+=((2*b*d-(u+v)*b*b)*l-b*b*(1+R('4.168')/w))/2
  cross+=b/w
  lo+=min(b*l,b/w)
  hi+=max(b*l,b/w)
 total-=(cross**2+max(lo**2,hi**2))/2
print(float(total))
assert total>R('2619.82')
