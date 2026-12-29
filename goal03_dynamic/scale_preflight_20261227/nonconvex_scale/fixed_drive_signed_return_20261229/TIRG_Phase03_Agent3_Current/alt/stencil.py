from fractions import Fraction as F
from math import factorial,comb
W={(0,1):1872,(0,2):-189,(0,3):16,(1,1):-720,(1,2):27,(2,1):144}
A={(y,d):F(w*d**3,432) for (y,d),w in W.items()}
def moment(i,j):
 return sum(c*d**j*sum(F(comb(i,b)*y**(i-b),b+1) for b in range(i+1)) for (y,d),c in A.items())
print('weights',A)
for n in range(4):print('moments',n,[moment(n-j,j) for j in range(n+1)])
def full(i,j,k,ab=True):
 return sum((abs(c) if ab else c)*sum(F(comb(i,t)*comb(i-t,s)*y**(i-t-s)*d**(s+j+k),t+1)*F(6*factorial(s)*factorial(j)*factorial(k),factorial(3+s+j+k))for t in range(i+1)for s in range(i-t+1))for (y,d),c in A.items())
for n in range(3):
 for i in range(n+1):
  for j in range(n+1-i):
   assert full(i,j,n-i-j,False)==int(n==0)
def fee(n,ab=True):
 ans=0
 for i in range(n+1):
  for j in range(n+1-i):
   k=n-i-j
   v=full(i,j,k,ab)/(factorial(i)*factorial(j)*factorial(k))
   print('ijk',i,j,k,v)
   ans+=abs(v)
 return ans
assert fee(3,False)==F(13,10)
# Positive one-dimensional kernels (exact masses)
assert sum(A.get((y,d),0)for y in range(3)for d in range(1,4))==1
for d,z in enumerate([3,-3,1],1):assert sum(A.get((y,d),0)for y in range(3))==z
assert A[1,1]+2*A[2,1]==-1 and A[1,2]==F(1,2) and A[2,1]==F(1,3)
# y d^2 contributes (1/2) E[T^2], y^2 d contributes (1/3) E[T]
mass=F(1,4)+F(1,2)*F(3,5)+F(1,3)*F(3,4)+F(3,6)
assert mass==F(13,10)
assert F(2867,10)-mass*F(3440000000,250**3)>F(49,100)
print('PASS mixed 3rd derivative threshold with margin > 0.49')
# Bivariate polynomial for the three spectral inputs before order-statistic averaging.
from collections import defaultdict
poly=defaultdict(F)
for (y,d),w in A.items():
 for i in range(y+1):
  for j in range(d+1):
   poly[i,j]+=w*comb(y,i)*comb(d,j)*(-1)**(i+j)
assert {k:v for k,v in poly.items() if v}=={
    (0,0):1,(0,3):-1,(1,0):F(1,2),(1,2):F(-1,2),(2,0):F(1,3),(2,1):F(-1,3)}
print('PASS separated spectral identity')
