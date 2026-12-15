"""Gaussian tail intervals using integer Horner, exact numerator grid 1e-7."""
from mpmath import iv
from functools import lru_cache
from math import factorial
from fractions import Fraction as F
from scipy.special import ndtri
iv.dps=200
R=iv.mpf
step=10**7
P=10**180
phi0=int((R(P)/iv.sqrt(2*iv.pi)).a)
assert phi0+1>R(P)/iv.sqrt(2*iv.pi)
limits=[(5,180),(10,380),(18,820)]
for b,n in limits:
 assert R(b)*(R(2)*iv.exp(R(b*b)/2)/P+(R(b*b)/2)**n/factorial(n))<R('1e-87')
coeff=[P//(2*j+1) for j in range(limits[-1][1])]
iv.dps=52
@lru_cache(maxsize=None)
def cdf(x):
 # Q(x) +/- 1e-84 for |x|<=18, prior to outward conversion
 assert isinstance(x,int) and abs(x)<=18*step
 n=next(n for b,n in limits if abs(x)<=b*step)
 t=x*x
 den=2*step*step
 r=0
 for j in range(n-1,-1,-1):
  r=coeff[j]-(t*r)//(den*(j+1))
 y=P//2-x*phi0*r//(P*step)
 pad=P//10**84
 return R([y-pad,y+pad])/P
def rr(x):return R(x.numerator)/x.denominator
def seed(p):return int(round(-float(ndtri(float(p)/2))*step))
def grid_up(w):
 u=int(float(w.b)*step)+2
 assert R(u)/step>=w
 return u
def pair(h,z):
 # C=E(2V_h^2-m)+, m=2e^-2h sinh²(z sqrt(2h)).
 w=iv.sqrt(2*h)
 v=grid_up(w)
 q=R(z)*w/step
 ex=iv.exp(2*h)
 e=iv.exp(q)
 m=(e-1/e)**2/(2*ex)
 C=ex*(cdf(z-2*v)+cdf(z+2*v-6))-2*(m+1/ex)*cdf(z)
 # w<=(v/step), also >=(v-3)/step
 assert R(v-3)/step<=w
 return C,m
if __name__=='__main__':
 for x in [0,1,3,5,7,10,12,15,18]:print(x,cdf(x*step))
