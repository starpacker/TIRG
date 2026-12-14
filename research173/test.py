import numpy as np
from scipy.special import ndtr,ndtri
from math import exp,sqrt,pi
c=2*ndtri(.8)**2
Rp=-exp(-c/4)/(4*sqrt(pi*c))
T=np.array([[.85,.15],[.15,.85]])
k4=4
c4=2*(1+.7)/(1-.7)
goal=1+(c/4+.5)*c4/k4**2
print('predicted',goal)
# DP indexed by twice the total edge weight
p=np.zeros((2,6*4096+1));p[:,0]=.5
for n in range(2,4097):
 q=np.zeros_like(p)
 for i in range(2):
  for j in range(2):
   b=2+2*i+2*j
   q[j,b:6*n+1]+=T[i,j]*p[i,:6*n+1-b]
 p=q
 if n in (64,256,1024,4096):
  assert abs(p.sum()-1)<1e-11
  g4=c/(k4*n)
  r=p.sum(0)@ndtr(-np.sqrt(g4*np.arange(p.shape[1])/2))
  shift=(r-.2)*n/(-c*Rp)
  print(n,r,shift)
assert abs(shift-goal)<.002
