import numpy as np
from pathlib import Path
data=np.loadtxt(Path(__file__).with_name('clock.csv'),delimiter=',')
def opt(l):
 x=np.linspace(1,8,2049)
 z=np.arange(1.6,3,.01)[:,None]
 y=np.log(np.cosh(x))
 c=z/np.tanh(z/4)
 g=np.maximum(0,(1-np.exp(-y))*y-c*(1-np.exp(-y/2))**2)
 t,p,f,u=data.T
 h=t/1000
 tail=g@((np.exp(-(x[:,None]-2*h)**2/(4*h))+np.exp(-(x[:,None]+2*h)**2/(4*h)))/np.sqrt(4*np.pi*h))*(7/2048)
 a=tail+l*c+(u+np.sqrt(p*f/2))/1e13
 i,j=np.unravel_index(a.argmin(),a.shape)
 print(l,z[i,0],t[j],a[i,j])
opt(.004709);opt(.001443)
