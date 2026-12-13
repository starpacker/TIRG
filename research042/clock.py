from fractions import Fraction as F
from math import isqrt,factorial
unit=10**28
def up(x):return F((x.numerator*unit+x.denominator-1)//x.denominator,unit)
def sqrt(x):return F(isqrt(int(x*unit*unit))+1,unit)
m=F('.000466')
gap=F('.000067')
v=F('5.132e-9')
err=(sqrt(gap**2+v)-gap)/2
eps=F('.0005')
X=Y=B=C=F(0)
for j in range(64):
 a=F(228*j,100000)
 u=a/F('.16')
 M=up((1+eps)*(m+u*err)+(1+1/eps)*F(1,10**7)*(a**3/F('.12'))**2)
 s=up((1+eps)*(sqrt(F('3.8e-8'))+u*sqrt(v)))
 W=M*M+s*s
 assert Y>=X*X
 Z=M*X+s*sqrt(Y-X*X) if X*X*W<=Y*M*M else sqrt(W*Y)
 Y=up(Y+12*(Z+W))
 X=up(X+2*M)
 B=up(B+F('3.37')*a**4/16000)
 C=up(C+2*sqrt(sqrt(W)*F('4.26')/16000)*a*a)
 print(j+1,*map(float,[M,s,X,Y,B,C]))
def expup(x):
 assert 0<=x<1
 return sum(x**j/factorial(j) for j in range(21))+2*x**21/factorial(21)
z=Y/X
for k in range(1000,4000):
 h=F(k,10**6)
 if sum(z**j/factorial(2*j) for j in range(14))>expup(z*(F(1,2)-h/X)):break
else:raise ValueError()
print('H0 total sqrtH L',*[float(a) for a in (h,h+B+sqrt(X)*C,sqrt(X)+C,sqrt(Y/12)+C)])
