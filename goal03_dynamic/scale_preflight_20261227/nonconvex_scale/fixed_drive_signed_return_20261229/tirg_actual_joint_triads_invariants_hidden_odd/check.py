from itertools import product
from fractions import Fraction as F
p=(288,180,0,-108); m=(72,-36,108,0)
for a in [(1,2,0,6),(0,3,1,5),(1,-1,-1,1),(1,5,1,11)]:
 assert sum(x*y for x,y in zip(a,p))==sum(x*y for x,y in zip(a,m))==0
assert 288+5*180==1188 and F(3,2)*1188/2==891
charges={'e':(1,0),'E':(-1,0),'b':(0,1),'B':(0,-1),'c':(1,1),'C':(-1,-1)}
mon=set()
for word in product(charges,repeat=3):
 if tuple(sum(charges[k][i] for k in word) for i in (0,1))==(1,2):
  mon.add(''.join(sorted(word)))
assert mon=={'bbe','Ecc'},mon
print("Two-triad invariants, exact quotient coefficient, unique degree-three k monomials:",mon,"PASS")
