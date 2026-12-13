from fractions import Fraction as Q
from math import isqrt
def up(x):
 m=10**16
 return Q(isqrt(int(x*m*m))+1,m)
def ceil(x):return Q(-(-x*10**14//1),10**14)
def env(d,n=64):
 L=0
 for j in range(n+1):
  a=ceil((Q('12.4')+up(Q('12.6'))*(up(L)+up(d)))**4/10**7)
  if j<n:L+=64*a/n
 return L,64*a,L+2*up(L*d)+64*a
if __name__=='__main__':
 for n in (64,128):
  for d in (40,44,45,46,190,200):
   print(n,d,*map(float,env(d,n)))
def eneg(d):
 # e > 2.71828
 return Q(100000,271828)**d
def budget(n):
 m=112*n//64
 # pi(H>=12000) <= exp(61.5 log20 - 11400)
 assert 11400-3*Q(123,2)>11000
 L,B,T=env(200,n)
 assert L<7300 and T<125000 and (up(L)+up(200))**2<11000
 tv=(3*n+1)*eneg(200)
 assert tv<Q('1e-83')
 # KL tail on a path event; 2R+2L, C=.16, b=62
 b=Q(16,100)*64
 factor=(1+2*b/n)**n
 R=200-5
 assert Q(28,10)**5<231
 cap=Q(231)*eneg(200)*(2*R+1+2*b*(2*R+62)*factor+b*(2*R+62)*factor)
 assert cap<Q('1e-70')
 a=143
 assert env(38,n)[2]<a
 total=2*(a+1)*Q(271829,100000)**a*tv
 # integrate in slabs to d=200
 prev=a
 for d in range(38,200):
  next_t=ceil(env(d+1,n)[2])
  assert next_t>=prev
  total+=2*(m+3)*eneg(d)*(next_t-prev)
  prev=next_t
 total+=2*cap
 print(n,'TV',float(tv),'remainder',float(cap),'KL change',float(total))
 assert total<Q('1e-12')
if __name__=='__main__':
 for n in (64,128):budget(n)
