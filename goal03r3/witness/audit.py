"""Independent exact checks of the passive rank-one inequalities."""
from fractions import Fraction as F
from itertools import product
from math import prod

def mul(A,B):
 return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def trace(A):
 return sum(row[i] for i,row in enumerate(A))

def finite():
 # Symmetric kernel with a negative eigenvalue before taking its fourth power.
 K=[[F(x,10) for x in row] for row in [[1,6,3],[6,0,4],[3,4,3]]]
 assert all(sum(x)==1 for x in K)
 K2=mul(K,K)
 P=mul(K2,K2)
 A=[1,-2,3]
 B=[-3,5,1]
 f=lambda x,y:A[x]*B[y]
 pair=lambda d:sum(P[x][y]*f(x,y)**d/3 for x,y in product(range(3),repeat=2))
 m2=m4=F()
 cross=[F() for _ in range(4)]
 for ix in product(range(3),repeat=5):
  E=list(zip(ix,ix[1:]))
  p=prod(P[x][y] for x,y in E)/3
  O=[f(x,y)-f(y,x) for x,y in E]
  z=F(sum(O),4)
  m2+=p*z**2
  m4+=p*z**4
  for j in range(4):cross[j]+=p*O[0]*O[j]
 assert all(t<=0 for t in cross[1:])
 assert m2<=pair(2)/2 and m4<=2*pair(4)
 print('finite ratios second and fourth',float(m2/pair(2)),float(m4/pair(4)))
def gaussian():
 # Independent unit variance circular OU legs. A and B AR(1) correlations.
 # Tf=A^T D B. E|Tf|^4 by conditioning on B then one complex Wick pairing.
 for a,b in [(F(0),F(0)),(F(3,10),F(4,5)),(F(9,10),F(99,100))]:
  X=[[a**abs(i-j) for j in range(5)] for i in range(5)]
  Y=[[b**abs(i-j) for j in range(5)] for i in range(5)]
  D=[[F((j==i+1)-(i==j+1),4) for j in range(5)] for i in range(5)]
  G=mul(mul(mul(list(zip(*D)),X),D),Y)
  m2=trace(G)
  m4=2*(m2**2+trace(mul(G,G)))
  formula=(1-a*b)/2-(a-b)**2/8*sum((4-j)*(a*b)**(j-1) for j in range(1,4))
  assert m2==formula and m2<=F(1,2) and m4<=8
  print('Gaussian ratios second and fourth',float(m2),float(m4/4))
if __name__=='__main__':
 finite()
 gaussian()
