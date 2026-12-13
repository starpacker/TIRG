from scipy.integrate import quad
from scipy.stats import norm
from math import *
l=.425
z=2.1
c=z/tanh(z/4)
def g(x):
 y=x+log1p(exp(-2*x))-log(2)
 return max(0,(1-exp(-y))*y-c*(1-exp(-y/2))**2)
s=sqrt(2*l)
tail=quad(lambda x:g(x)*(norm.pdf((x-2*l)/s)+norm.pdf((x+2*l)/s))/s,acosh(exp(z)),inf)[0]
print(tail)
print(c*.008143+.000196944+sqrt(.000982403*.000071809/2)+.001259909)
assert tail<.001259909
