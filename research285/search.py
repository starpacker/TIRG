import numpy as np
from scipy.optimize import differential_evolution
x=np.arange(.01,4,.004)
X=.051833;Y=.013262;g=.72
def obj(u):
 c,d,y,r,b,h,j,v=u
 D=4*(3*g-1-h)-1/c-1/d-2/j
 if D<=0:return 1
 p=32*1.04*1.061*d
 a=.052368/64+25*.00115**2
 k=(1-r-g)*.006361
 def deriv(t):
  z=np.maximum(0,t*(1+h)-g+r+h)
  w=np.maximum(0,t*(1+h)-g-r)
  return np.arctanh(t)-x+2*c*(t-(1-r)*x)+p*(1+h)*((2*a+8*y*(z*z+w*w))*(z+w))
 lo=0;hi=1
 for _ in range(15):
  t=(lo+hi)*.5
  m=deriv(t)>0
  lo=np.where(m,lo,t)
  hi=np.where(m,t,hi)
 t=np.minimum(x,t)
 z=np.maximum(0,t*(1+h)-g+r+h)
 zz=z*z+np.maximum(0,t*(1+h)-g-r)**2
 F=t*x-((1+t)*np.log1p(t)+(1-t)*np.log1p(-t))/2
 al=.5+j+v
 W=np.maximum(0,F-.054)/2
 l=np.minimum(h,W/(2*al))
 bonus=2*l*(W-l*al)
 val=(x*x/2-F+c*(t-(1-r)*x)**2+p*(a*zz+2*y*zz**2)-b*x*x-bonus)/x**4
 L=3.34/(1+1.18*h)
 P=(1+h)*(.000001176+np.sqrt(X)*.000083+64*322e-9)+.72*64*.000015
 return (val.max()*Y+b*X+k*k/D+p*2*1.949e-8/(4*y)+.0106**2/(4*v)+P)/(1-np.exp(-L))
if __name__=='__main__':
 print('ref',obj([.3266,.80888,.03612,.07535,.001154,0,1e7,1e7]))
 z=differential_evolution(obj,[(.25,.8),(.4,4),(.008,.3),(0,.18),(.00005,.008),(.001,.13),(.5,80),(.1,15)],seed=285,tol=1e-6,popsize=6,maxiter=65)
 print(z.x,z.fun)
