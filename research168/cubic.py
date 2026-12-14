from fractions import Fraction as R
from itertools import product
K={p:9*sum(i*i for i in p) for p in product(range(-3,4),repeat=3) if sum(i*i for i in p)<=9}
def tensor(r):
 return sum(R((p+q+K[k]-6*r)**2,(1+p)*(1+q)*(1+K[k])) for i,p in K.items() for j,q in K.items() if (k:=tuple(-x-y for x,y in zip(i,j))) in K)
for r in (0,4):
 H=tensor(r)
 print(r,float(H),float((R('0.275')+R('6.75')*r)**2+H/2)**.5)
 assert (R('.275')+R('6.75')*r)**2+H/2<45**2
a=R(0)
S=R(0)
for j in range(64):
 S+=a*a
 a+=R('.001')*(R('2.28')-R('2.68')*a)
assert R('.000005')*61*S<R('.000120')
assert (R('41.01')**2+R('44.82')**2)<R('60.94')**2
