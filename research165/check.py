import numpy as np
import mpmath as mp
from math import pi,sqrt
from scipy.special import roots_legendre
mp.mp.dps=48
K=3
k=np.arange(1,K+1)
c=np.log((pi*k)**2)
r=2*(c[-1]-c)
def target(c):
 z=np.arange(1,len(c)+1)
 w=2/(pi*z)**4
 h=2/(pi*z)**2
 return w@(c-c[-1])+c[-1]/45+h@(np.exp(-c)-np.exp(-c[-1]))+np.exp(-c[-1])/3
print('constant',target(np.log((pi*np.arange(1,50001))**2)),'K3',target(c))
def test(n):
 a=mp.sqrt(mp.mpf('.71')/n)
 p=(mp.log(n)+float(c[-1]))/n
 assert p*n>abs(r).sum()
 def eq(b):
  return (1-p)*mp.cosh(b)+p*mp.sinh(b)/b+sum(float(v)*b*mp.sinh(b)/(b*b+(j*mp.pi)**2)/n for j,v in enumerate(r,1))-mp.cosh(a)
 b=mp.findroot(eq,a)
 rho=mp.sech(a)**n
 D=mp.sqrt(.71/(2*mp.pi))*mp.exp(-mp.mpf('.355'))
 def diff(s):
  t=b*s
  f=(1-p)*mp.cos(t)+p*mp.sinc(t)+sum(float(v)*t*mp.sin(t)/(t*t-(j*mp.pi)**2)/n for j,v in enumerate(r,1))
  return (f**n-mp.cos(a*s)**n)/(1+s*s)
 core=mp.quad(diff,[0,1,3,7,14])*rho/mp.pi
 # finite peak diagnostic; no claim of interval integration
 x,w=roots_legendre(240)
 s=x[:,None]*14
 j=np.arange(1,4001)[None,:]
 u=float(b)*s
 t=j*pi+u
 f=(1-float(p))*np.cos(u)+float(p)*np.sin(u)/t
 for i,v in enumerate(r,1):f+=v/n*t*np.sin(u)/(t*t-(i*pi)**2)
 peaks=14*w@((f**n)/(1+(t/float(b))**2)).sum(1)*float(rho)/pi
 print(n,'centered',float(n*n*(core+peaks)/D-mp.log(n)/45),'core',float(n*n*core/D-mp.log(n)/45),'peaks',float(n*n*peaks/D))
for n in (100,1000,10000,100000):test(n)
