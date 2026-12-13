import numpy as np
from scipy.optimize import minimize
# Ax: drift d0=1+9*(1-.243), diffusion coefficient lower bound with 9 if h<.757
d=1+9*.757
def cost(x,verbose=False):
 X,Y,a,b=x
 # tail E A^2, use (X^2+Y^2)^2 times 4 etc
 ux=6372/9/2*np.log(d/(d-9*a))-a*X/2
 uy=-61*np.log(1-b)-b*Y/2
 V=(X**.5+Y**.5)**2
 # F_Diff <=sqrt(40) (Ax+Ay)
 tail=80*(X*X+Y*Y)*(np.exp(ux)+np.exp(uy))
 cap=.016*.0004*(np.sqrt(4858)+np.sqrt(tail))**2/(1-.0004*.65*V)
 if verbose:print(x,ux,uy,tail,V,cap)
 return cap
q=minimize(cost,[1100,245,.22,.5],bounds=[(910,1360),(160,300),(.1,.65),(.2,.7)],method='Nelder-Mead',tol=1e-10)
cost(q.x,True)
