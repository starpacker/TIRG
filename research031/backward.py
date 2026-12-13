from fractions import Fraction as F
from math import factorial,isqrt
from functools import lru_cache
scale=10**36
def ceil(x):return F(-(-x*scale//1),scale)
def up(x):return F(1+isqrt(int(x*scale**2)),scale)
@lru_cache(None)
def expbound(x):
 assert 0<=x<400
 u=x/512
 a=sum(u**k/factorial(k) for k in range(18))
 b=a+2*u**18/factorial(18)
 a=F(int(a*scale),scale);b=ceil(b)
 for _ in range(9):
  a=F(int(a*a*scale),scale);b=ceil(b*b)
 return a,b
def expupper(x):return expbound(x)[1] if x>=0 else ceil(1/expbound(-x)[0])
# Integrate in fourth-root variable. Right derivative and left probability.
def fourth(x):return F(isqrt(isqrt(int(x*10**32))),10**8)
s=90
h=F('.028');sig=F('.000272')
def inverse(z):return (z**4/10**7+F('.00133'))/F('.713')
l=fourth(10**7*(F('.713')*h-F('.00133')))
u=fourth(10**7*(F('.713')*F('.6')-F('.00133')))+F(1,10**8)
assert inverse(l)<=h and inverse(u)>=F('.6') and l>F('12.4')
N=2000
mid=0
for j in range(N):
 x=l+j*(u-l)/N;y=x+(u-l)/N
 prob=expupper(-(x-F('12.4'))**2/7)+expupper(F('2.18')-600*inverse(x))
 mid+=ceil(prob*(expupper(s*inverse(y))-1)*4*y**3*(y-x)/(10**7*F('.713')))
small=(expupper(s*h)-1-s*h)*sig**2/(s*h*h)
delta=ceil(mid+small+F('1e-12'))
print('small, tail, sum',float(small),float(mid),float(delta))
m=F('.000466');v=F('3.8e-8');k=F('4.977e-6')
r=F('2.28')/1000
def even(n):return r**4*n**5/(5*16000)
def error(n):
 e=even(n)
 C=2*up(up(m*m+v)*F('4.26')/16000)*r*r*n**3/3
 return ceil(up(2*m*n)*C+up(k)*n*(n*up(m*m+v)+F('4.26')*e+up(F('6.74')*e))/2)
alpha=F(1,s)+F('.00024')
beta=F('1.01')*alpha
def source(n):return ceil(error(n)+101*F('6.08')*even(n)+n*(F('1.01')*delta+m/100))
# A(t) = integral of D. A'<=source(t)+beta A. Backward weights on small slabs.
J=16
t=F(1,J)
growth=expupper(beta*t)
weights=F(1);A=0
for j in range(64*J,0,-1):
 A+=ceil(weights*source(j*t)*(growth-1)/beta)
 weights=ceil(weights*growth)
D=source(64)+beta*A
assert D<F('.02')
# bound integral over [48,64] using the same positive growth kernel
AR=0;weights=F(1)
for j in range(64*J,0,-1):
 AR+=ceil(weights*source(j*t)*(growth-1)/beta)
 weights=ceil(weights*growth)
 if j==48*J+1:weights-=1
rev=alpha*(AR+48*D)+64*delta
out=D+rev+(64*m+rev)/100+141*F('6.08')*even(64)+D/40+F('.001559')+error(64)
print('D rev gap total',*[float(z) for z in (D,rev,error(64),out)])
assert out<F('.014')
