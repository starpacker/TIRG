from fractions import Fraction as Q
from math import isqrt,factorial
def root(x):
 assert x>=0
 return Q(isqrt(int(x*10**20))+1,10**10)
def ep(x):
 return sum(x**i/factorial(i) for i in range(40))
def core(H,h):
 h=Q(h); H=Q(H)
 l=root(root(24*H))
 assert Q('2.591')**4>45 and Q('3.36')**2>Q(45,4)
 assert Q('.14')**2>Q('12.2')*4/2500
 assert Q('.791')**2>Q(90,144)
 S=Q('2.591')*l**3/6
 G=root(164*H+S*S)
 M=82+Q('3.36')*l*l
 assert h*M<1
 assert (root(2*H)+root(82))**2/2+(l+Q('2.591'))**4/24<12000
 assert 123*ep(Q(500-123-190,123))>500
 v=246*h
 HS2=640**2+6495*l*l+Q('30.75')*24*H
 N=h/4*((root(2*h*HS2)+root(15*v**3)/6)**2+Q('.75')*l*l*v*v)
 loss=0
 for i in range(80):
  t=Q(i+1,80)
  g=root(164*H*(1-Q(i,80)))+S*root(t*root(t))
  f=Q('.14')*H*(1-Q(i,80))
  d=h*(g+f)
  r=(root(M)*h*f/2+Q('.791')*d*d)**2/(2-h*M)
  w=l*(d+h*G)
  loss=max(loss,r+N+v/8*(w+min(w,h*(8*H+f*l))))
 z=(1-Q(1+int(loss*10**8),10**11))**1000/2-Q('2.71828')**(-95)
 assert z>0
 return int(z*10**10),float(loss)
if __name__=='__main__':
 for H in [100,150,200,250,300,400,500,600,800,1000,1200]:
  for h in ['.001','.0005']:
   z,L=core(H,h)
   print(H,h,'move >',z/1e10,'loss',L)
