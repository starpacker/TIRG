from core import *
from functools import lru_cache
def ceil(x):return -(-x.numerator//x.denominator)
def up(x):return Q(ceil(x*10**10),10**10)
@lru_cache(None)
def clock(n,d):
 z=0
 for i in range(n+1):
  a=up((Q('12.4')+root(7)*(root(z)+root(d)))**4/10**7)
  if i<n:z+=a*64/n
 return (root(z)+root(d))**2,ceil(z+2*root(z*d)+64*a)
def check(n,H,d,k):
 # passive Chernoff H >=H0
 a=Q(123,2)
 u=up(Q(str(round(__import__('math').log(H/a)+.001,4))))
 assert ep(u)>H/a
 J=H-a*(1+u)
 while clock(n,d)[0]>=J:d-=1
 assert clock(n,d)[0]<J
 m=7*n//4
 eps=(2*n+1)*Q('2.71828')**(-d)
 T=clock(n,k)[1]
 low=(T+Q('2.71829')**T)*eps
 high=(T+1)*eps
 c=T
 for i in list(range(k,100,4))+list(range(100,200,10)):
  j=i+4 if i<100 else i+10
  b=clock(n,j)[1]
  assert b>=c
  high+=2*(b-c)*(m+3)*Q('2.71828')**(-i)
  c=b
 # tail d=200
 total=Q('10.24')*462*(1+Q('20.48')/n)**n
 high+=2*231*Q('2.71828')**(-200)*(401+3*total)
 print(n,H,'d',d,'eps',float(eps),'T',T,'minus',float(low),'plus',float(high),flush=True)
 return low,high
if __name__=='__main__':
 assert ep(1)>Q('2.71828') and ep(1)+Q(2,factorial(40))<Q('2.71829')
 for n in [64,128]:
  for H,d,k in [(200,31,12),(250,46,20),(300,61,24),(400,90,36),(500,116,44),(600,140,52),(800,182,64),(1000,218,76),(1200,249,84)]:
   check(n,H,d,k)
