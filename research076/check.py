from fractions import Fraction as F
from itertools import product
from math import prod
K=[1+9*sum(i*i for i in p) for p in product(range(-3,4),repeat=3) if sum(i*i for i in p)<=9]
assert len(K)==123 and sum(K)==6495 and sum(i*i for i in K)==408471 and sum(i**3 for i in K)==28106151
assert sum(F(1,i) for i in K)<F('4.168')
n=123
def check(p,x,y,z):
 m=prod(range(1,p,2))
 assert F(x)**p>m*F('4.168')**(p//2)
 assert F(z)**(3*p)>prod(range(1,3*p,2))*F('4.168')**(3*p//2)
 assert (F(y)-F('.001')*F('11.1')/6*F(z)**3)**p>m*F('4.414')**(p//2)
assert F('11.1')**2>n
check(2,'2.05','2.17','3.21')
check(4,'2.69','2.93','4.42')
check(6,'3.21','3.59','5.36')
check(8,'3.66','4.3','6.3')
def tr(a,b,c):return 28106151+F(3,2)*408471*a*a+F(3,4)*6495*b**4+F(123,8)*c**6
j=(tr(*map(F,['2.05','2.69','3.21']))+2*tr(*map(F,['2.17','2.93','3.59'])))/3
assert 6495+F(123,2)*F('3.66')**2<7320
assert 6495+F(123,2)*F('2.69')**2<6950
assert 145**2>3*6950
assert 86**2>6495+F('.002')*408471
gy=86+F('.082')*F('3.21')**3/6+F('3.59')**3/6
k=7320*F('2.93')*gy
# negative trapezoid contribution
d=(2*F('2.69')*145*6950)/12
loss=((j+k)/4+d)/10**9
print(float(j),float(k),float(d),float(loss),float(loss/2)**.5)
assert loss<2*F('.069')**2

