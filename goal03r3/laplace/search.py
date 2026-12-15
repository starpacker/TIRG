import numpy as np
from pilot import opt
def gen(R,s,u,H,n,verbose=False):
 v=s*u
 T=.00025*s**3-.954*s-v
 J=round(500*T*v*((H/v)**n-1)/n/2)*2
 k=round(np.hypot(s,0)*np.sqrt(1-(R/s)**2)/2*(.25*s**3+500*T*(.00075*s**2-.954)))
 a,b,m,r=opt(s,u)
 pos=2*k*np.arccosh(s/R)-J*(-np.log1p(-(v/H)**n))-.0625*s**4-23*s**2-250*T*T+s**4*min(m,r)
 t=np.arange(R,280,.1)[:,None];z=np.arange(.0,320,.2)[None,:]
 A=2*k*np.arccosh(t/R)-.06249*t**4
 D=250*np.maximum(.00025*t**3-.954*t-z,0)**2
 W=J*np.log(np.maximum(1.e-100,abs(1-(z/H)**n)))
 L=J*np.log(np.maximum(1.e-100,abs(1-(t/H)**n)))
 G=np.maximum(W,np.where(t>H,L,-1e20))
 C2=np.where(z>=110,250*np.maximum(0,.0002475*z**3-2.66*z)**2,0.)
 e=np.where(z<=t,A-D+G,-1e20)
 f=A-D-C2+np.maximum(0,L)
 if verbose:
  print('a b k J pos',a,b,k,J,round(pos/1.e6,3))
  for y in (e,f):
   i,j=np.unravel_index(y.argmax(),y.shape)
   print('neg',round(t[i,0],3),round(z[0,j],3),round(y[i,j]/1.e6,4),round((pos-y[i,j])/1e6,4))
 return (k,J,k*2+n*J,np.round([pos/1e6,(pos-max(e.max(),f.max(),0))/1e6],4))
if __name__=='__main__':
 for R,s in [(165,178),(165,180),(165,182),(165,184),(165,186),(165,188),(170,186),(170,190),(175,192),(160,176),(155,170),(150,165)]:
  print(R,s,gen(R,s,.85,s+11,8,True))
