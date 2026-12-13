from fractions import Fraction as F
from math import factorial
for j in range(16000):
 x=F(j,4000)
 if x<F('.75'):continue
 e=sum((2*x)**i/factorial(i) for i in range(26))
 y=x+F(1,4000)
 assert y-(e-1)/(e+1)<F('.266')*x*x
print('tanh OK')
