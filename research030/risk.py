from fractions import Fraction as F
from math import factorial,isqrt
def root(x):return F(isqrt(int(x*10**50))+1,10**25)
def expup(x):
 assert 0<=x<=1
 return sum(x**j/factorial(j) for j in range(21))+2*x**21/factorial(21)
m=F('.000466');v=F('3.8e-8')
k=F('4.977e-6')
assert k>12*m*m+6*root(v*(k-4*m*m))
assert k>4*m*m+v and v<2*m*m
x=128*m;y=k*4096
u=y/x
H=F('.001559')
assert sum(u**j/factorial(2*j) for j in range(16))>expup(u*(F(1,2)-H/x))
a=F('2.28');w=F('3.37')
assert a*F('.064')<F('.16')
assert F('.24')+4*F('.03')+F('.16')**3/F('.12')<F('.5')
assert root(w*w+2*w)<F('4.26')
b=w*a**4*64**5/(16000*5*10**12)
C=2*root(root(m*m+v)*F('4.26')/16000)*a*a*64**3/(3*10**6)
t=F('.001642')
print('x y H B C total',*[float(q) for q in (x,y,H,b,C,H+b+root(x)*C)])
assert H+b+root(x)*C<t
# Positive right rectangles, fixed-point integer powers rounded down.
d=expup(t)-1
M=10**24
def power(z,n):
 r=M
 while n:
  if n%2:r=r*z//M
  z=z*z//M
  n//=2
 return r
def risk(n):
 K=8192
 assert n%2==0 and 64*d<1
 total=0
 for i in range(1,K+1):
  z=M-(-(-M*d.numerator*64*i*i//(d.denominator*K*K)))
  total+=power(z,n)*K*K//(K*K+64*i*i)
 return F(8*total*7,K*M*22)/expup(n*t)
for n in [212,214,216]:
 r=risk(n);print(n,float(r))
 if n==214:assert r>F('.2004')
