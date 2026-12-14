from pilot import *
from scipy.special import ndtr,ndtri
a,b=np.load(root/'research197/clocks.npy').T[:2]
r=np.sqrt(2*np.maximum(a,b))+.0013
for L in (2.521,3.34):
 for j in (.601,.55,.50,.45):
  M=(u/2*np.exp(-15.5*r*r))**(32/31)*j
  T=2*L*(ndtr(ndtri(M)+r)+ndtr(ndtri(M*(-np.expm1(-L))/(2*L))+r))
  print(L,j,np.quantile(T/u,[.5,.99,1]),np.mean(np.maximum(0,T-.226*8*u*L/2.521)))
