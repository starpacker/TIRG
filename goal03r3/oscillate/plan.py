"""Choose supporting planes. Deterministic parameter selection only."""
import numpy as np
from scipy.optimize import minimize
from math import sqrt,acosh
rad=[110,124,133]
K=[9_100_000,34_000_000,28_500_000]
def H(x,a,i):
 t,u,v=x
 w=1/24000-.5/a**2
 v*=1e6
 j=max(0,.00025*t**3-.999*t-u+w*v)
 q=max(0,.00025*t**3-1.954*t-.0000305*v)
 Y=.0625*t**4+23*t*t
 A=250*j*j+Y+a*v/24-u**4/24-41*u*u
 L=max(0,1-.0908*u*u/sqrt(max(A,1))) if i else 0
 P=(Y+a*v/24 if not i else (410*max(0,u-119)**3 if i==1 else .999*u**4/24))
 Pp=(0 if not i else (1230*max(0,u-119)**2 if i==1 else .999*u**3/6))
 v0=P+.9999*L*(A-.0908**2*u**4/(1-L))+250*q*q-sum(2*k*acosh(t/r) for k,r in zip(K,rad) if r<=a)
 dt=(.25*t**3+46*t)*(1 if not i else .9999*L)+.9999*L*500*j*(.00075*t*t-.999)+500*q*(.00075*t*t-1.954)-sum(2*k/sqrt(t*t-r*r) for k,r in zip(K,rad) if r<=a)
 du=Pp+.9999*L*(-500*j-u**3/6-82*u-4*.0908**2*u**3/(1-L))
 dv=(a/24 if not i else .9999*L*(500*j*w+a/24))-500*.0000305*q
 return v0/1e6,np.array([dt/1e6,du/1e6,dv]),L
def solve(a,b,i):
 def f(x):return H(x,a,i)[:2]
 result=min([minimize(f,[min(b,a+3),u,v],jac=True,bounds=[(a+1e-8,b),(1,240),(0,67.5)],options={'ftol':1.e-14,'gtol':1e-9}) for u,v in [(135,.1),(165,0),(180,3.)]],key=lambda m:m.fun)
 x=result.x
 F,G,L=H(x,a,i)
 slack=F+min((a-x[0])*G[0],(b-x[0])*G[0])+min((240**4-x[1]**4),-x[1]**4) *0
 slack+= min((240**4-x[1]**4)*G[1],-x[1]**4*G[1])/(4*x[1]**3)+min((67.5-x[2])*G[2],-x[2]*G[2])
 print(a,b,i,round(F,4),round(slack,4),x.round(7),round(L,8))
 return [a,b,i,*x,L]
if __name__=='__main__':
 cuts=[110,114,118,124,126,128,130,133,137,141,150]
 data=[solve(a,b,i) for a,b in zip(cuts,cuts[1:]) for i in range(3)]
 np.savetxt('planes.txt',data,fmt=['%d']*3+['%.10f']*4)
