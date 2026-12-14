from fractions import Fraction as F
from math import factorial
R=1200;h=F('.001')
a=F('.42');b=F('.80');eps=F('1e-10')
C=a**3/6+a*b*b/2
D=a*a*b/2+b**3/4
print(float(C*C+D*D),float(C*81*b*b))
for d in ['.248','.249']:
 z=F(d)
 print(float((41*F('1.01')**2+(23))/(R**4)+(a**4+6*a*a*b*b+F('1.5')*b**4)/24/R**2+h*z*z/4),float(F(1,64000)))
 gain=F('.01')*(81*b*b*C*h-81*b*b*F('2.1')/R**2-81*b*b*F('.07')*eps/R-580*eps/R*h*z)-F('1e-7')*53**2/R
 print(float(gain))
for k,v in [(2,F('.45')),(2,F('.7')),(0,F(2))]:
 L=h/48-F('.00856')/R-F(1 if k else 3,2*R**2)
 m=(F('.0009')+F(k,R))**2/(4*L)
 print(float(m),float((1+v+m)/8-F('.062')))
