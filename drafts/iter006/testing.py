import math
from scipy.integrate import quad
h=.017
b=math.acosh(math.exp(h))
for n in range(12,28,2):
 v=quad(lambda z:math.cos(b*z)**n/(1+z*z),0,math.pi/(2*b))[0]
 r=math.exp(-n*h)*v/math.pi
 d=math.exp(h)-1
 a=math.exp(-n*h)*quad(lambda z:(1-d*z*z)**n/(1+z*z),0,1/math.sqrt(d))[0]/math.pi
 print(n,r,a,.5*math.erfc(math.sqrt(n*h)))
