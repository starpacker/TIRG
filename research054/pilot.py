import numpy as np
from scipy.special import ndtr
from math import sqrt,exp,pi
def h(lo,hi):
 b=.94*lo/64
 w=(1e7*b)**.25
 z=3.99+(w-15.66)/1.87
 assert z>=3.99
 c=1.87/(w*z)
 R=.94/.06*4*(c+3*c*c+6*c**3+6*c**4)*exp(-z*z/2)/(z*sqrt(2*pi))
 # lower Mill by explicit shift
 y=z-.35
 while exp(-y*y/2)/sqrt(2*pi)*y/(1+y*y)<R:y-=.01
 if y>z-.35:raise ValueError
 v=y-sqrt(2*hi)
 return exp(-v*v/2)/(sqrt(2*pi)*v)
for l in [.41,.45,.5,.55,.6,.7,.8]:
 points=np.r_[np.linspace(l,1.5,201),np.linspace(1.5,4,101)[1:],np.linspace(4,38.4,101)[1:]]
 p=h(*points[:2])
 a=sum((y-x)*h(x,y) for x,y in zip(points,points[1:]))
 z=np.arange(3,6,.01)
 v=(z-2*l)/np.sqrt(2*l)
 bound=.008994*z/np.tanh(z/4)+3*a+np.sqrt(2*p*a)+2*np.sqrt(2*l)*(np.exp(-v*v/2)/np.sqrt(2*pi)-v*ndtr(-v))
 print(l,p,a,z[bound.argmin()],bound.min())
