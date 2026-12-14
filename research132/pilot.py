from cone import *
import numpy as np
from scipy.special import gammaincc,ndtr,ndtri
def preview():
 x,p=np.array([(float(x.mid),float(p.mid)) for x,p in cone()]).T
 b=np.arange(.004,.016,.00001)[:,None]
 a=1e-7*x*x
 u=np.sqrt(b/a)/2
 V=124*126*a*gammaincc(64,u)-b*gammaincc(62,u)
 loss=V[:,0]+np.diff(V)@p[1:]
 for t in np.arange(.34,.61,.02):
  w=.94*t/64
  z=3.99+((1e7*w)**.25-15.66)/1.87
  c=1.87/((1e7*w)**.25*z)
  old=94/6*4*(c+3*c**2+6*c**3+6*c**4)*np.exp(-z*z/2)/np.sqrt(2*np.pi)/z
  r=loss/np.maximum(1e-20,t/64-b.ravel())
  i=r.argmin()
  print(t,b[i,0],r[i],old,ndtr(np.sqrt(2*t)+ndtri(r[i]/2)))
if __name__=='__main__':preview()

