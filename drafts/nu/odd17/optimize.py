from spectral9 import *
import numpy as np
from scipy.optimize import minimize
def budget():
 Y=[F(0)]
 _,z=bounds()
 for u in z:Y.append(Y[-1]+6*u)
 def d(i,j):
  k=i-j
  # normalized by 2mu
  p=F(j,j+1)**j/(j+1)
  x=2*m*min(k*rho(k),p*k*k)
  return 2*(m*x+up(v*(Y[k]-x*x)))
 a=[sum(d(i,j) for i in range(48,64))/16 for j in range(48)]
 b=[d(j+1,j) for j in range(0,48,2)]
 return a,b
def run():
 a,b=budget();w=np.array(a+b,float)
 x=np.linspace(-1,1,2001)
 def coef(x):
  u=(x[:,None]**np.arange(47,-1,-1))
  r=(1-x*x)/(1+(1+x)*sum(x**j for j in range(96))/16)
  return (u*np.sqrt(r[:,None]))[:,0::2],(u*np.sqrt(r[:,None]))[:,1::2]
 def fun(t,xx):
  e,f=coef(xx)
  p,q=t[:48:2],t[1:48:2];r=t[48:]
  den=p*q+(p+q)*r
  h=(q*e+r*(e+f))/den;k=(p*f+r*(e+f))/den
  return (e*h+f*k).sum(1),np.c_[np.stack([h*h,k*k],2).reshape(len(xx),48),(h-k)**2]
 s=[.95,-.95,0,.75,-.75,.99,-.99];t=np.ones(72)
 for j in range(18):
  xx=np.array(s)
  z=minimize(lambda t:t@w*1000,t,jac=lambda t:w*1000,bounds=[(.0001,None)]*72,method='SLSQP',constraints={'type':'ineq','fun':lambda t:1-fun(t,xx)[0],'jac':lambda t:fun(t,xx)[1]},options={'ftol':1e-10,'maxiter':250})
  t=z.x
  v=fun(t,x)[0];s.append(x[v.argmax()])
  print(j,z.success,t@w,v.max(),s[-1])
  if v.max()<1.00001:break
 t=np.ceil(t*max(1,v.max())*1.001*10000).astype(int)
 print('cap',2*(float(sum(bounds()[0][48:]))+w@t/10000))
 np.savetxt('weights.txt',t,fmt='%d')
if __name__=='__main__':run()
