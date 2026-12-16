from math import *
import numpy as np
from scipy.optimize import differential_evolution
def energy(t,a,b,u):
 h=.001
 C=a**3/6+a*(b*b+u*u)/2
 D=b*(a*a+u*u)/2+b**3/4
 E=u*(a*a+b*b)/2+u**3/4
 f=81*b*b+45*u*u
 W=a**4+6*a*a*(b*b+u*u)+1.5*(b**4+u**4)+6*b*b*u*u
 q=(h*C-.999*a/t**2)**2+(h*D-.918*b/t**2)**2+(h*E-(1+.954*u)/t**2)**2
 F=250*q*t**6+W*t**4/24+(a*a/2+41*b*b+23*u*u)*t*t
 D0=max(0,.00025*t**3-(.954+u)*t)**2*250+250*t*t*(a*a+b*b)+.0625*t**4+23*t*t
 gain=.01*t**4*f*(h*C*t-a/t)-1e-7*f*f*t**4
 return max(F,D0)-gain
def base(t,w):return .0625*t**4+23*t*t+250*max(0,.00025*t**3-.954*t-w)**2
if __name__=='__main__':
 for t in [90,94,97,100,103,105,110,115,120,125,130,135,140,145,150,155,160,163]:
  p=differential_evolution(lambda pars:energy(t,*pars),[(0,1),(0,1),(.1,1)],seed=12,tol=1e-7)
  u=p.x[2]
  print(t,round(p.fun),round(base(t,t)-p.fun),round(base(t,u*t)-p.fun),p.x.round(4),flush=True)
