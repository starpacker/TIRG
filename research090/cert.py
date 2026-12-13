from fractions import Fraction as F
from itertools import product
from math import isqrt
K={i:sum(t*t for t in i) for i in product(range(-3,4),repeat=3) if sum(t*t for t in i)<=9}
r=max(2*v*sum(F(1,w+K[j]) for i,w in K.items() if (j:=tuple(x-y for x,y in zip(k,i))) in K) for k,v in K.items() if v)
s=max(v*sum(F(1,9*w*K[j]) for i,w in K.items() if w and (j:=tuple(x-y for x,y in zip(k,i))) in K and K[j]) for k,v in K.items() if v)
assert r<80 and s<F('1.68')**2
print('lattice',float(r),float(s))
a=F('.2');b=F('.004');p=4
# directed integer fixed point
M=10**8
def down(t):return int(t*M)
def up(t):return -((-t*M)//1)
def weight(y,upper):
 # exp(y) between (1+y/4096)^4096 and (1-y/4096)^-4096
 if upper:x=(M*M*4096+4096*M-y-1)//(4096*M-y)
 else:x=M+y//4096
 for _ in range(12):x=(x*x+(M-1 if upper else 0))//M
 return (M*x+(x+148*M-1 if upper else 0))//(x+148*M)
def phi(A):
 z=isqrt(A*M*M)+1
 den=M-336*z//10000-1
 return min(A*800000,(40000*A*M+den-1)//den) if den>0 else A*800000
best=-M
C=up(122*a+6372*b)
for j in range(9,81):
 # d/t = (.757b-b^2)t + b+.9514a-2ab+(a-a^2)/t
 D=down((F('.757')*b-b*b)*j+b+F('.9514')*a-2*a*b+(a-a*a)/(j+1))
 L=down((a/(j+1)+b)/2)
 H=up((a/j+b)/2)
 for A in range(1200):
  num=C-D*A
  w=weight(H*(A+1),True) if num>=0 else weight(L*A,False)
  val=phi(A+1)-M+(num*w+p*M-1)//(p*M)
  if val>best:best=val;loc=(A,j)
 assert C-D*1200<0 and D*weight(L*1200,False)>p*800000*M
print(best/M,loc)
assert best<-M*7//10
