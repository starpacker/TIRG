"""No draws. Exact rational tail calculation, separate conditional integration
and a finite Gaussian rejection-channel check of weighting and collapse."""
from fractions import Fraction as F
from math import sqrt,log,pi
from scipy.integrate import quad
import numpy as np
n=14
y=2*np.pi*np.arange(n)/n
e=np.sqrt(2)*np.cos(3*y)
g=-np.sqrt(2)*9*np.sin(3*y)
mask=np.abs(np.fft.fftfreq(n)*n)<3.5
assert abs(np.mean(e**4)-1.5)<1.e-13
assert np.max(abs(np.fft.ifft(np.fft.fft(g*g)*mask)-81))<1.e-12
assert np.max(abs(np.fft.ifft(np.fft.fft(e**3)*mask)-1.5*e))<1.e-12
lo=F(81**2*16,10**7);hi=F(5*9**4*24,10**7)
def phi(a):
 z=min(a/4,a-1)
 x=64*(a*a+z*z-1)-32*a*z
 assert x==(96*a*(a-1) if a<=F(4,3) else 60*a*a-64)
 # unrestricted saddle, from the 3 independent blocks
 u,v,w=2*a,2*(a-z),-2*z
 b=48*u+16*v;c=16*v+48*w
 assert b>0 and c>=0
 assert -64+a*b-(a-1)*c-(48*u*u+16*v*v+48*w*w)/4==x
 return x
for a in [F(11,10),F(4,3),F(163,100),F(2)]:
 print(a,phi(a),float(lo*phi(a)),float(hi*phi(a)))
assert phi(F(11,10))*hi<1 and phi(F(163,100))*lo>1
assert phi(F(2))==176 and 128*lo>1
assert 64*F(11,10)*F(1,10)*hi<1
print('pure shift chi exponent per amplitude^4, reverse and passive',float((176*lo-1)/16),float((128*lo-1)/16))
# Isolate the central-score integral after analytic elimination of the prefix.
# Divide by exp(176*A) before integrating to avoid overflow.
from math import exp
def ratio(a,b):return (exp(a-b)+exp(-a-b))/(1+exp(-2*b))
for A in [1,100,10000]:
 def f(x):return (exp(-240*A)*ratio(0,x)+ratio(.5*x,x))*exp(-x*x/(256*A))
 I=quad(f,0,500,epsabs=1e-13)[0]/sqrt(256*pi*A)
 print('A, log unrestricted second moment/A, scaled prefactor',A,176+log(I)/A,I*sqrt(A))
 assert 0.06<I*sqrt(A)<0.09
# Check the degree gap on exact two-mode polynomial examples around the saddle.
# State=(constant, cosine); accepted residual in the reverse proposal.
def energy(x):
 m,r=x
 return (m*m+82*r*r)/2+(m**4+6*m*m*r*r+F(3,2)*r**4)/24
def drift(x):
 m,r=x
 return m+m**3/6+m*r*r/2,82*r+m*m*r/2+r**3/4
def cost(x,y):
 return sum((v-u+d/1000)**2*250 for u,v,d in zip(x,y,drift(x)))
for R in (10**3,10**4,10**6):
 x=F(0),F(R)
 for b in [F(2),F(3,2),F(-1,2)]:
  z=F(81*R*R,50000)*b,x[1]-drift(x)[1]/1000
  j=energy(x)-energy(z)+cost(x,z)-cost(z,x)
  assert j< -R**18*F(1,10**30)
 print('rejection log bound',R,float(j/R**18))
# General block lengths and smaller step. Determine the best linear price z
# independently by minimizing a convex quadratic on [0,alpha-1].
for a in [F(101,100), F(4,3), F(7,5), F(2)]:
 for d in (1,2,3,100,10**6):
  n=48*d;b=16*d;m=n+b
  z=min(a-1,b*a/m)
  assert (n*a*a+b*(a-z)**2+n*z*z-m)/d==phi(a)
  assert m*a*(a-1)/d==64*a*(a-1)
print('time subdivision check passed')
