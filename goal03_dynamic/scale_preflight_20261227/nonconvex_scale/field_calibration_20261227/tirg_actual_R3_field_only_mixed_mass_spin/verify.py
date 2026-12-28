from fractions import Fraction as F
from itertools import product
ks=[9*sum(a*a for a in p) for p in product(range(-3,4),repeat=3) if sum(a*a for a in p)<=9]
N=len(ks); assert N==123
z=sum((F(1,k+1) for k in ks),F(0))
z2=sum((F(1,k+1)**2 for k in ks),F(0))
c=1+z/2
q4=6*(N-sum((F(k+1)/(k+c) for k in ks),F(0)))
assert F('1.065')**2>=z2
assert F('2.904')**2>=z+4*F('1.065')
assert F('6.372')**2>=q4
assert F('54.42')**2>=N+82*z+N*q4/2
assert 1/c>F('0.3242649')
h=F(1,250)
for name,k,L,erup,margin in [('b',18,F('22.186'),'0.000528304','0.0007687'),('c',45,F('49.186'),'0.001171241','0.0001258')]:
    assert L >= k+1+F('6.372')/2
    error=h*h/2*F('2.904')*L+h**3/6*F('54.42')*L
    assert error<F(erup)
    strict=h*F('0.3242649')-error
    assert strict>F(margin)
    print(name,'remainder upper',float(error),'negative strict margin',float(strict))
for name,k,L,margin in [('b',18,F('21.23'),'0.0007915'),('c',45,F('48.15'),'0.0001504')]:
    a=F(k+1)
    assert L*L>=a*a+a*z+q4/4
    error=h*h/2*F('2.904')*L+h**3/6*F('54.42')*L
    strict=h*F('0.3242649')-error
    assert strict>F(margin)
    print(name,'tight remainder upper',float(error),'tight negative strict margin',float(strict))
