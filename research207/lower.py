from fractions import Fraction as R
from math import factorial,comb
def diff(f):
 return sum((-1)**(9-i)*comb(9,i)*f(R(i,9)) for i in range(10))
for j in range(9):assert diff(lambda t:t**j)==0
for u in [R(1,2),R(1,10),R(1,1000)]:
 z=(1+u)**2/4
 exact=diff(lambda t:z*t*t/(1+u*t))
 b=-R(factorial(9),9**9)*z*u**7
 for i in range(10):b/=1+u*R(i,9)
 assert b==exact
 print(u,float(-b/256))
k=diff(lambda t:t**10/(9*2**10))/256
assert k>0
print('KL floor',k,float(k))
