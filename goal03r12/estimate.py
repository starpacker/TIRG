"""Explore conditional pointwise bounds. No physical trajectories."""
from itertools import product
import numpy as np
r=2.670105867352688
k=np.array([9*sum(i*i for i in a) for a in product(range(-3,4),repeat=3) if 0<sum(i*i for i in a)<=9])
q=k+r
c0=r/2+1-61.5*(r-1)
A=(r-1)*r/2+30.75
L=(.008*np.sqrt(405)+.01*r/3)**2*(81/(81+r))**2
B=.01*r*(k/q).sum()
# aD for quadratic, dD for active, never sum over zero mode
def price(x,a,d,b=None):
 h=.25-L/d
 z=A+(r-1)/2*k
 b0=(z-a*q*q/4).max()
 if b is None:b=b0+.001
 W=(a*q/2)*(1-np.sqrt(np.maximum(0.,1-4*(z-b)/(a*q*q))))
 C=c0+B*x+(A-r*r/4)*x*x-r*x**4/12+W.sum()
 u=.68*x*x
 def f(v):return (b-r*x*x/6)*v-r*v*v/12-2.25*h*max(v*v,u*v)
 y=max([0.,u,np.clip(6*(b-r*x*x/6-2.25*h*u)/r,0,u),max(u,(b-r*x*x/6)/(r/6+4.5*h))],key=f)
 return C+f(y),y,b,W.sum()
if __name__=='__main__':
 print(L)
 for delta in [.35,.45,.55,.6,.7,.8]:
  for x in [0,3,5,7,9,10,11,12,13]:
   val,a=min((price(x,a,delta-a),a) for a in np.arange(.03,delta-4*L,.01))
   print(delta,x,round(a,3),np.round(val,3))
