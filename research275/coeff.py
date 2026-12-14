from fractions import Fraction as Q
from math import factorial as f,comb
from collections import defaultdict
def coeff(t,N):
 w=defaultdict(Q)
 for i in range(N+1):
  for j in range(N+1):
   for l in range(min(i,j)+1):
    w[i+j-2*l]+=(t/2)**(i+j)*Q(f(l)*comb(i,l)*comb(j,l),f(i)*f(j))
 z=sum((t*t/4)**k/f(k) for k in range(N+1))
 return [w[j]/z for j in range(2*N+1)]
if __name__=='__main__':
 for t in [Q(0),Q(1,8),Q(7,20)]:
  v=coeff(t,10)
  assert v[0]==1 and coeff(-t,10)==[(-1)**j*a for j,a in enumerate(v)]
  print(float(t),[float(v[i]) for i in range(4)],float(sum(x*x*f(i) for i,x in enumerate(v))))
