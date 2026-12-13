from mpmath import iv as I
from fractions import Fraction as F
from math import comb
I.dps=50
Q=I.mpf
m=Q('.001771');v=Q('.0000002413');k=Q('.00005737')
assert k>12*m*m+6*I.sqrt(v*(k-4*m*m)) and v<2*m*m
Y=64**2*k
b=64*m
# uniform check monotone dependence of 2 mu^2+sqrt(v(z-4mu^2))
assert k>4*m*m+v
d=Q('.000031041')
h=I.log((I.exp(1)+I.exp(-1))/2)
c=h-(I.exp(2)-1)/(I.exp(2)+1)/2
def loss(n):
 if n==0:return 0
 C=n*n*(k/24+(m*m+v)/2)
 return n*m*(1-I.exp(-C/(n*m)))
def forward(N):
 E=0;R=0
 scale=I.exp(Q(1)/(130*N))
 for j in range(1,112*N+1):
  n=Q(min(j,64*N))/N
  l=loss(n)
  if j<=64*N:E=E*scale+(scale-1)*(130*d+l)
  if j>48*N:R+=(d+(E+l)/130)/N
 return E,R
def direct(N):
 # E upper by exponential kernel, reverse costs via integrating the ODE
 E=0;E48=0;scale=I.exp(1/(Q(130)*N))
 for j in range(64*N):
  z=(scale-1)*(130*d+loss(Q(j+1)/N))
  E+=z*scale**(64*N-1-j)
  if j<48*N:E48+=z*scale**(48*N-1-j)
 return E,(E-E48)+48*(d+(E+loss(64))/130)
def residual(x):
 B=(1+2*h)*x
 cost=c*(Y-2*x)+4*4096*v+((Q('.25')+h*h)*Y-B*B)/16
 return 2*x-I.exp(Q('-.156'))*((Q('1.156')-x)*B-cost)
for calc in (forward,direct):
 E,R=calc(16)
 print(calc.__name__,E,R)
 for x in (Q(0),b):
  total=E+R+residual(x)
  print('total',x,total)
  assert total<Q('.062021')
a=Q('.93239');beta=Q('.03')
L=2*(a/96+beta/4)*Y+(a*a/(16*beta)-Q(1)/3)*4096*v
t=Q('.01344')
for x in (Q(0),b):
 rho=I.exp(-x)*(1+a*Q('1.07')*x+4*beta*x*x-L)
 print('rho',rho)
 assert rho>I.exp(-t)
v0=I.exp(t)-1
assert 36*v0<1
r=I.atan2(6,1);term=r
for j in range(1,27):
 term=Q(6)**(2*j-1)/(2*j-1)-term
 r+=comb(26,j)*(-v0)**j*term
risk=I.exp(-26*t)*r/I.pi
print('26 risk',risk)
assert risk>Q('.2004')

