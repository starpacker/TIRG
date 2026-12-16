from value import *
from pilot import energy
from scipy.optimize import minimize_scalar
s=137.5
rad=[110,124,133]
K=[9_100_000,34_000_000,28_500_000]
def f(t):return sum(2*k*np.arccosh(max(1,t/r)) for k,r in zip(K,rad))
def icost(t):
 M=.0000305*t**3
 A=t*(.00025*t*t-1.954)
 r=max(0,(A-t**4/(12000*M))/M)
 return init(t)+t**4*r/24+C(t,r)
J=energy(s,.1,0,.9858)
print('source',f(s),J,f(s)-J)
for a,b in zip(rad,rad[1:]+[150]):
 p=minimize_scalar(lambda t:potential(t)[0]*1e6-f(t),bounds=(a,b),method='bounded')
 q=minimize_scalar(lambda t:icost(t)-f(t),bounds=(a,b),method='bounded')
 print(a,b,p.x,-p.fun,q.x,-q.fun)
print('far',f(150)-.06249*150**4-C(150,0))
print('sig', .5*s*(1-.9858))
print('bestu',minimize_scalar(lambda u:energy(s,.1,0,u),bounds=(.981,.989),method='bounded'))
