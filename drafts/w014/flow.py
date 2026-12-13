import numpy as np
def solve(b,u,dt=.0001):
 a=0;r=0;N=0
 while b>0:
  c=.757-b
  v=1-2*a+2*c*u
  va=.9514-0 if False else .9514
  # Q term for alpha includes +1 and -a^2
  l=v*b+.9514*a
  m=c*u*u*b+(a-1)*a
  h=min(dt,b/2/l)
  r+=h*(6372*b+122*a)
  a+=2*m*h
  b=max(0,b-2*l*h)
  N+=1
  if N>10000 or a>=9.5:return 10000,0,0
 return r-61*np.log(1-a/9.5626),a,N
for b in [.1,.2,.3,.4,.5]:
 for u in [15,20,25,30,35,40,45]:
  r,a,N=solve(b,u)
  print(b,u,round(2*(r+19)/b,1),round(a,2),N)
