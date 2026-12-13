from fractions import Fraction as F
from itertools import product
q=[1+9*sum(i*i for i in v) for v in product(range(-3,4),repeat=3) if sum(i*i for i in v)<=9]
a=F(1,2000000)
u=F(246,1000)
m=a*sum(i*i for i in q)
assert m-u*u/8>F('.196')
assert (m*m+2*a*a*sum(i**4 for i in q))<F('.208')**2
assert 105*(u*u/24)**2<F('.026')**2
assert F('1.85')**2*36>123
assert 3*(123*sum(i*i for i in q))*a*a<F('.00615')**2
assert 3*(a*123)**2<F('.000107')**2
d=[F('.196'),a*sum(q),a*123/6]
b=[F('.234'),F('.00615')+82*F('.000107'),F('1.85')*F('.000107')]
print('ratios',*[float(y/x) for x,y in zip(d,b)])
for x,y in zip(d,b):assert y<20*x
assert 1/(2*(1/d[0]+400))>F('.00123')
print('uniform',float(1/(2*(1/d[0]+400))))
import numpy as np
from scipy.special import ndtr,ndtri
w=np.loadtxt('research033/rows.csv',delimiter=',')
out=[]
for row in w:
 X,g,bx,ww=row[4:8]
 P=6*max(0,bx-X)
 def lower(p):
  D=sum(float(i)*j for i,j in zip(d,[1,X,p]))
  B=sum(float(i)*j for i,j in zip(b,[1,X,p]))
  return .5/(1/D+(B/D)**2)
 # B/D increasing in P; use smallest D separately
 D=float(d[0])+float(d[1])*X+float(d[2])*X**2
 R=(float(b[0])+float(b[1])*X+float(b[2])*P)/(float(d[0])+float(d[1])*X+float(d[2])*P)
 L=.5/(1/D+R*R)
 out.append([L,ndtr(ndtri(L)-np.sqrt(ww/2000))])
print(np.quantile(out,[0,.5,1],axis=0))
np.savetxt('research034/bounds.csv',out,delimiter=',')
