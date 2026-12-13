from math import *
from scipy.integrate import quad
m=.001883;v=2.574e-7;w4=3.6e-6
for s in [130,150]:
 h=.032
 c4=(exp(s*h)-1-s*h-(s*h)**2/2-(s*h)**3/6)/h**4
 G=quad(lambda x:expm1(s*x)*min(w4**2/(x-m)**4,exp(-((1e7*x)**.25-12.4)**2/12.6)),h,.6)[0]
 delta=s*v/2+s**2*sqrt(v)*w4/6+c4*w4*w4/s+G
 print(s,c4,G,delta)
 D=0;E=0;Y=0;rev=0
 for j in range(113):
  n=min(j,64)
  X=2*n*m
  C=n*(m*X+sqrt(v*(Y-X**2)))/2
  sc=n*m
  L=sc*(1-exp(-C/sc)) if n else 0
  D=E+L
  d=delta+D/s+exp(-16)*(1+.078732)**n*(.00365+112*.078732)
  if j>=49:rev+=d
  if j<64:
   E+=d;Y+=12*(m*X+sqrt(v*(Y-X**2))+m*m+v)
 H=X/2-X*X/Y*log(cosh(sqrt(Y/X)))
 print('D,rev,L,H,other',D,rev,L,H,(sc-H)*(1-exp(-C/(sc-H))),D+rev+H+(sc-H)*(1-exp(-C/(sc-H))))
