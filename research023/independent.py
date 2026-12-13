# Independent rational lattice sums in integer units, rounding upward.
from itertools import product
from collections import defaultdict
from fractions import Fraction as F
from mpmath import iv
from math import comb
grid=10**15
def ceil(a,b):return (a+b-1)//b
K={p:1+9*sum(i*i for i in p) for p in product(range(-3,4),repeat=3) if sum(i*i for i in p)<=9}
def sub(a,b):return tuple(i-j for i,j in zip(a,b))
def plus(a,b):return tuple(i+j for i,j in zip(a,b))
pair=defaultdict(int)
for i,j in product(K,repeat=2):
 pair[plus(i,j)]+=ceil(grid,K[i]*K[j])
d={i:grid for i in K}
for _ in range(5):
 high=sum(ceil(d[i],K[i]) for i in K)
 low=sum(2*grid**2//(2*q*grid+high) for q in K.values())
 result={}
 for i,q in K.items():
  R=sum(ceil(d[j]*pair[sub(i,j)],grid*K[j]) for j in K)
  den=2*q*grid+low
  result[i]=min(d[i],ceil(2*q*grid**2,den)+ceil(2*q*grid**2*R,3*den**2))
 d=result
M=sum(ceil((q-1)*d[i],q) for i,q in K.items())
T={i:sum(ceil((9*sum(x*y for x,y in zip(i,j)))**2*d[j],K[i]*K[j]) for j in K if sub(i,j) in K) for i in K}
H=sum(ceil(4*M*(q-1)+8*T[i]*q,q)**2 for i,q in K.items())
mu=F(M*M+2*grid*sum(T.values()),grid**2*10**7)
# Direct ordered quadruple sum with fourth index fixed by momentum.
B={(i,j):9*sum(x*y for x,y in zip(i,j)) if plus(i,j) in K else 0 for i,j in product(K,repeat=2)}
tensor=0
for i,j in product(K,repeat=2):
 neg=tuple(-x-y for x,y in zip(i,j))
 for k in K:
  l=sub(neg,k)
  if l not in K:continue
  n=8*(B[i,j]*B[k,l]+B[i,k]*B[j,l]+B[i,l]*B[j,k])
  tensor+=ceil(grid*n*n,K[i]*K[j]*K[k]*K[l])
var=F(6*H+tensor*grid,12*grid**2*10**14)
print('mean variance tensor',float(mu),float(var),tensor/grid)
assert mu<F('.001771') and var<F('2.413e-7')
iv.dps=60
Q=iv.mpf
m=Q('.001771');v=Q('2.413e-7')
R=0
for j in range(64):R+=8*m**2*(2*j+1)+12*v+12*iv.sqrt(v*R)
b=64*m
a=Q('.93239');beta=Q('.03')
q=a/96+beta/4
L=2*q*(R+4*b*b)+(a*a/(16*beta)-Q(1)/3)*4096*v
t=Q('.01339')
for x in [Q(0),b]:
 rho=iv.exp(-x)*(1+a*Q('1.07')*x+4*beta*x*x-L)
 print('rho',rho)
 assert rho>iv.exp(-t)
for n in (24,26,28):
 a=Q(6);d=iv.exp(t)-1
 assert d*a*a<1
 term=iv.atan2(a,1);total=term
 for j in range(1,n+1):
  term=a**(2*j-1)/(2*j-1)-term
  total+=comb(n,j)*(-d)**j*term
 risk=iv.exp(-n*t)*total/iv.pi
 print(n,risk)
 if n==26:assert risk>Q('.2007')
