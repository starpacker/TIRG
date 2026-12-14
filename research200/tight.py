from math import sqrt
from itertools import product
K=[9*sum(i*i for i in p) for p in product(range(-3,4),repeat=3) if sum(i*i for i in p)<=9]
def test(r):
 a=sum(t/(1+t+.5*r) for t in K)-sqrt(.5*sum(t*t/(1+t+.5*r)**3 for t in K))
 z=.27*sqrt(a)
 return a,z+sqrt(z*z+6*(123-r-a))
for i in range(17):print(i,test(i))
