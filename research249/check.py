from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
k=(0,1,0)
l=(1,-1,0)
neg=lambda a:tuple(-i for i in a)
add=lambda a,b:tuple(x+y for x,y in zip(a,b))
F=defaultdict(Q)
for a,b in product([k,l,neg(k),neg(l)],repeat=2):
 c=add(a,b)
 if sum(i*i for i in c)<=9:F[c]-=9*sum(x*y for x,y in zip(a,b))*Q(1,4)
print(dict(F))
assert F[1,0,0]==Q(9,2) and F[-1,2,0]==Q(-9,2)
r=list(range(48,65,4))
w=[i-56 for i in r]
assert sum(i*i for i in w)==160
for i in range(5):
 d=lambda j:abs(j-r[i])-abs(j-r[-1-i])
 assert d(64)-d(0)==d(112)-d(48)==-4*w[i]
assert 2*Q(2,16)*96*160==3840

