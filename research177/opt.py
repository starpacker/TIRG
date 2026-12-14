import numpy as np
from scipy.optimize import differential_evolution
x=np.arange(.005,5,.005)
t=np.tanh(x);f=x*x/2-np.log(np.cosh(x))
def obj(v):
 g,c,d,y,r,b=v
 l=2.521
 if g<.678:return 1
 a=4*(3*g-1)-1/c-1/d
 if a<=0:return 1
 z=np.maximum(0,t-g+r)
 k=.000120*(1+np.sqrt(64*1.061*.116))+(1-r-g)*.006361
 q=(f+c*((1-r)*x-t)**2+d*64*1.061*((2.08*.000466+26*.00115**2)*z*z+2.08*y*z**4)-(b+c*r*r)*x*x)/x**4
 return (q.max()*.016990+(b+c*r*r)*.0552+d*64*1.061*2.08*.000176**2/(4*y)+k*k/a+.000001176+np.sqrt(.0552)*.000120+64*(g*.0000335+164e-9))/(1-np.exp(-l))
if __name__=='__main__':
 for u in [0,.1]:
  a=differential_evolution(obj,[(.678,.8),(.22,.6),(.5,6),(.001,.2),(0,u),(0,.005)],tol=1e-7,seed=177)
  print(a.x,a.fun)
