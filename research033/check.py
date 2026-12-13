from itertools import product
from fractions import Fraction as R
q=[1+9*sum(i*i for i in v) for v in product(range(-3,4),repeat=3) if sum(i*i for i in v)<=9]
a=R(1,2000000)
m=a*sum(i*i for i in q)
lo=m-(m*m+2*a*a*sum(i**4 for i in q))/2-R(246,1000)**2/8
assert lo>R(175,1000)
assert 123*sum(i*i for i in q)<(sum(q)+610)**2
assert (m+a*max(q)**2)**2*R(200,314)<R(166,1000)**2
print(lo,float(lo))
import csv,decimal as d
d.getcontext().prec=40
D=d.Decimal
with open('research033/rows.csv') as f:
 rows=list(csv.reader(f))[1:]
assert len(rows)==2560
for row in rows:
 x,g,b,w,l,r=map(D,row[4:])
 L=D('.175')-(D('.61')*x+D('.123')*((x*g).sqrt()-b))/4000
 c=w/4000
 assert abs(L-l)<D('1e-15')
 z=L/2*(-c-D('.166')*(2*c).sqrt()/L).exp()
 assert abs(z-r)<D('1e-15') and z>D('.00086')
print('passed',len(rows))
