import numpy as np
from scipy.optimize import minimize
def prior(u):return min(410*max(0,u-119)**3,.999*u**4/24)
def init(t):return .0625*t**4+23*t*t
def step(t,u,R):
 k=t*(t*t/24000-.5)
 d=250*max(0,.00025*t**3-.999*t-u+k*R)**2
 E=init(t)+t**4*R/24 -u**4/24-41*u*u
 return max(0,np.sqrt(max(d+E,0))-.0908*u*u)**2
def C(t,R):return 250*max(0,.00025*t**3-1.954*t-.0000305*t**3*R)**2
def potential(t):
 y=lambda x: (prior(x[0])+.9999*step(t,*x)+C(t,x[1]))/1e6
 p=minimize(y,[141,0],bounds=[(110,159),(0,20)],method='L-BFGS-B')
 return p.fun,p.x
if __name__=='__main__':
 for t in range(110,151):
  g,p=potential(t)
  a=min((init(t)+t**4*r/24+C(t,r))/1e6 for r in np.arange(0,2,.01))
  print(t,round(g,3),round(a,3),p.round(3))
