import numpy as np
from scipy.optimize import differential_evolution
x=np.arange(.005,5,.005)
t=np.tanh(x);w=(x-t)**2;f=x*x/2-np.log(np.cosh(x))
def obj(v):
 g,l,c,d,y=v
 if max(z*l*(1+(2*l/(1-np.exp(-l)))**(-r)) for z,r in ((.601,31/32),(.528,.8)))>g*8/3:return 1
 a=4*(3*g-1)-1/c-1/d
 if a<=0:return 1
 z=np.maximum(0,t-g)
 k=.000322*(1+np.sqrt(64*1.061*.116))+(1-g)*.006361
 q=(f+c*w+d*64*1.061*((2.08*.000466+26*.00115**2)*z*z+2.08*y*z**4))/x**4
 return (q.max()*.01786+d*64*1.061*2.08*.000176**2/(4*y)+k*k/a+.000001176+np.sqrt(.055764)*.000322+64*(g*.000061049+28e-9))/(1-np.exp(-l))
if __name__=='__main__':
 a=differential_evolution(obj,[(.60,.78),(2,3.3),(.22,.6),(.5,6),(.001,.2)],tol=1e-8,seed=130)
 print(a.x,a.fun)

