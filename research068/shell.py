from fractions import Fraction as F
from math import factorial
def expmin(x):return sum(x**i/factorial(i) for i in range(24))
assert expmin(F('.59'))**2>16**2*F(22,7)/250
assert expmin(F('.18'))>(1+F('.016')/(1-F('.016')))*(1+F('.15'))
assert F('1e-10')*(24**2+24**3+24**4)<F('.00004')
assert expmin(F(9))>113*48
for m in range(10,24):
 u=m+1
 dev=F('.002')+F('.0061')*u+F('.000167')*u**3
 sc=F('.3')+F('.02')*u+F('.002')*u**2+F('.0005')*u**3
 log=9-F('.04')*m**4+110+112*F('.59004')+64*(sc+4*dev+F('.18'))
 print(m,float(log))
 assert log<-37
u=10
dev=F('.002')+F('.0061')*u+F('.000167')*u**3
assert dev<F('.24')
