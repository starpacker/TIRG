from mpmath import iv
from math import factorial
R=iv.mpf
iv.dps=30
N=393216
assert iv.exp(-R('.0001')*(N-10))*sum(R(40)**i/factorial(i) for i in range(11))<R('.0005')
z=R('3.6')
assert iv.exp(-z*z/2)*z/(1+z*z)/iv.sqrt(2*iv.pi)>R('.0001')
z+=2
assert iv.exp(-z*z/2)/z/iv.sqrt(2*iv.pi)<R('1.2e-8')
# d>2, envelope .023(1+(d-2))^4
assert R('.023')*R('1.2e-8')*sum(factorial(4)/R(factorial(4-i))/z**i for i in range(5))<R('1e-9')
n=1024
dt=R(64)/n
a=lambda j:R('2.28')*(1-iv.exp(-R('.00268')*dt*j))/R('2.68')
J=D=R(0)
for j in range(n):
 r=a(j)/R('.16')
 u=a(j+1)
 m=R('1.0005')*(R('.00043438')-r*R('.00006812'))
 extra=2001*R('1e-7')*(u**3/R('.12'))**2
 B=R('3.37')*u**4/16000
 J+=dt*(m+extra+B-(R('.000262018') if j<3*n//4 else 0))
 lam=R('1.0005')*(R('.00084')-r*R('.00014'))
 tail=R('1.0005')*(R('527e-9')+a(j+1)/R('.16')*R('122e-9'))
 C=R('.000005')*35*u**2*iv.sqrt(2*J)
 # D' <= 2*lam*(J-D)+rest
 decay=iv.exp(-2*lam*dt)
 D=decay*D+(1-decay)*(J+(extra+B+tail+C)/(2*lam))
print(J,D,1-iv.exp(-D))
