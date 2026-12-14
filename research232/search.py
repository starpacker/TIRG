import numpy as np
from scipy.optimize import differential_evolution
x=np.arange(.006,5,.006)
X=.052368;Y=.013783
def obj(u):
 g,c,d,y,r,b=u
 D=4*(3*g-1)-1/c-1/d
 if D<=0:return 1
 p=32*1.04*1.061*d
 a=X/64+25*.00115**2
 k=(1-r-g)*.006361
 t=np.minimum(.97,np.tanh(x))
 def deriv(t):
  z=np.maximum(0,t-g+r)
  w=np.maximum(0,t-g-r)
  return np.arctanh(t)-x+2*c*(t-(1-r)*x)+p*((2*a+8*y*(z*z+w*w))*(z+w))
 lo=0;hi=1
 for _ in range(15):
  t=(lo+hi)*.5
  m=deriv(t)>0
  lo=np.where(m,lo,t)
  hi=np.where(m,t,hi)
 t=np.minimum(x,t)
 z=np.maximum(0,t-g+r)
 zz=z*z+np.maximum(0,t-g-r)**2
 val=(x*x/2-t*x+((1+t)*np.log1p(t)+(1-t)*np.log1p(-t))/2+c*(t-(1-r)*x)**2+p*(a*zz+2*y*zz**2)-b*x*x)/x**4
 print(val.max(),x[val.argmax()],c*r*r/(1+2*c)) if __name__=='probe' else None;return val.max()*Y+b*X+k*k/D+p*2*1.949e-8/(4*y)+g*64*.000022
if __name__=='__main__':
 z=differential_evolution(obj,[(.72,.72),(.21,.6),(.4,5),(.001,.3),(0,.2),(0,.006)],seed=232,tol=1e-6,popsize=6)
 print(z.x,z.fun)


