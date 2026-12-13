from fractions import Fraction as F
from math import factorial,isqrt
def expup(x):
 assert 0<=x<1
 return sum(x**j/factorial(j) for j in range(17))+2*x**17/factorial(17)
def ceil(x):return F(-(-x*10**18//1),10**18)
m=F('.001771');v=F('.0000002413');k=F('.00005737')
assert k>12*m*m and (k-12*m*m)**2>36*v*(k-4*m*m)
b=64*m;Y=4096*k
a=F('.93239');beta=F('.03');t=F('.01344')
loss=2*(a/96+beta/4)*Y+(a*a/(16*beta)-F(1,3))*4096*v
assert 1-loss>1/(1+t)
assert 1+a*F('1.07')*b+4*beta*b*b-loss>expup(b-t)
K=16384;w=expup(t)-1
assert 36*w<1
r=0
for j in range(1,K+1):
 s=F(6*j,K)**2
 r+=int(10**24*(1-w*s)**26/(1+s))
r*=F(6*7,K*22*10**24)/expup(26*t)
print('risk lower',float(r));assert r>F('.2003')
# elementary hyperbolic brackets by positive series and log via atanh
e=F(1)
for j in range(1,32):e+=F(1,factorial(j))
u=e+F(2,factorial(32))
def logcosh(y):
 c=(y+1/y)/2
 x=(c-1)/(c+1)
 z=sum(2*x**(2*j+1)/(2*j+1) for j in range(16))
 return z,z+2*x**33/(1-x*x)
h0=logcosh(e)[0];h1=logcosh(u)[1]
c=h1-(e*e-1)/(e*e+1)/2
N=64;d=F('.000031041')
E=R=0
mult=expup(F(1,130*N))
for j in range(1,112*N+1):
 n=F(min(j,64*N),N)
 z=n*(k/24+(m*m+v)/2)/m
 l=ceil(n*m*(1-1/expup(z)))
 if j<=64*N:E=ceil(mult*E+(mult-1)*(130*d+l))
 if j>48*N:R=ceil(R+(d+(E+l)/130)/N)
for x in [0,b]:
 assert Y>2*x
 B=(1+2*h0)*x
 C=c*(Y-2*x)+4*4096*v+((F('.25')+h1*h1)*Y-B*B)/16
 y=(F('1.156')-x)*B-C
 z=F('.156')
 out=E+R+2*x-y/(expup(z) if y>=0 else sum(z**j/factorial(j) for j in range(12)))
 print('rational',float(E),float(R),float(out))
 assert out<F('.062021')
