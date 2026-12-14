from pathlib import Path
import numpy as np
from scipy.special import ndtri
from scipy.optimize import minimize
a,b,g,h=np.load(Path(__file__).resolve().parents[1]/'research197/clocks.npy').T
v=np.sort(a)/np.mean(a);w=ndtri((np.arange(len(a))+.5)/len(a)*.5+.5)
print(np.mean((np.sqrt(v)-1)**2),np.mean(w*w*v),np.std(v))
v=v[5::11];w=w[5::11]
def cost(z):
 alpha,beta,gamma=z
 k=(v-beta-gamma)/2/alpha;u=w*gamma/2/alpha
 t=np.sqrt(np.maximum(k,0))+np.cbrt(u)
 for i in range(10):t-=(t**3-k*t-u)/(3*t*t-k)
 return alpha*5+beta+gamma*e+np.mean(t*t*(v-beta)-alpha*t**4-gamma*(t-w)**2)
for e in [.025,.035,.045,.055,.065,.2]:
 s=minimize(cost,[.07,.84,1],bounds=[(.00001,None),(-2,2),(.00001,None)])
 print(e,s.fun,s.x)
