import numpy as np
from scipy.optimize import differential_evolution
for R in [320,350,375,400,425,450]:
 for v in [.36,.40,.44]:
  def obj(z,pr=False):
   a,b=z
   x=np.arange(1,1.51,.01)*R
   u=v*R/x
   C=a**3/6+a*(b*b+u*u)/2
   D=b*(a*a+u*u)/2+b**3/4
   E=-u*(a*a+b*b)/2-u**3/4
   f=81*b*b+45*u*u
   gain=.01*f*(.001*C*x-.999*a/x)-1e-7*f*f
   U=a**4+6*a*a*(b*b+u*u)+1.5*(b**4+u**4)+6*b*b*u*u
   forward=(1/64000-((.001*C-.999*a/x**2)**2+(.001*D-.918*b/x**2)**2+(.001*E+(1+.954*u)/x**2)**2)/.004)*x*x-U/24-41/x**2
   rev=(.954+u)/8-.0625-(23+250*((.954+u)**2+a*a+b*b))/x**2
   ok=gain+np.minimum(forward,rev)-(.954+u)/8+.0624
   if pr:print(R,v,a,b,min(ok),gain[0],min(forward-rev))
   return -min(ok)
  z=differential_evolution(obj,[(.05,.65),(.35,.92)],seed=1,tol=1e-5)
  obj(z.x,True)
