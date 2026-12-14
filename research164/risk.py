from mpmath import iv
from math import comb
iv.dps=50
R=iv.mpf
def exact(n,rho):
 assert n%2
 p=(1-iv.sqrt(1-rho*rho))/2
 return sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(n//2+1,n+1))
for d in ['.003763','.00374821','.001443','.004709']:
 r=1-R(d)
 n=1
 while exact(n+2,r)>R('.2'):n+=2
 print(d,n,exact(n,r),exact(n+2,r))
# N=2
for b in [R('.15'),R(1)]:
 rho=2*b/(iv.exp(b)-iv.exp(-b))
 u=rho*rho/2*(1/b-(1-iv.exp(-2*b))/(2*b*b))
 p=(1-iv.sqrt(1-rho*rho))/2
 print('uniform',u,'binary',p)
 assert u<p
