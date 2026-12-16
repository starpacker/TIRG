import numpy as np
def potential(dt=.25,steps=4):
 u=np.arange(0,220,dt)
 U=u[:,None]
 D=250*np.maximum(.000165*U**3-1.10*U-u,0)**2
 Jy=250*np.maximum(.001*u**3/6-.999*u-U,0)**2
 E=u**4/24
 gain=np.sqrt(.001)*5.74*U*U/2
 D=np.maximum(D,np.maximum(np.sqrt(np.maximum(Jy+E-E[:,None]-41*U*U,0))-gain,0)**2)
 v=np.zeros(len(u))
 for _ in range(steps):
  v=np.minimum(E,(v[:,None]+D).min(0))
 return u[:,None],v[:,None]
def target(t,u,v):
 R=np.r_[np.arange(0,1,.005),np.arange(1,6,.05),np.arange(6,30)]
 p=np.minimum(np.sqrt(1+R),(1.5+R)**.25)
 Jy=250*np.maximum(.001*t**3*(1.5+R)/6/p-.999*t*p-u,0)**2
 Ex=u**4/24+41*u*u
 Ey=t**4*(1.5+R)/24+23*t*t
 D=250*np.maximum(.000165*u**3-1.1*u-t*p,0)**2
 D=np.maximum(D,np.maximum(np.sqrt(np.maximum(Jy+Ey-Ex,0))-np.sqrt(.001)*5.74*u*u/2,0)**2)
 prev=np.minimum((v+D).min(0),Ey)
 leave=250*np.maximum(.00025*t**3-1.954*t-.0000305*t**3*R,0)**2
 return prev,leave,R
if __name__=='__main__':
 u,v=potential()
 for t in range(110,151):
  a,b,R=target(t,u,v)
  i=(a+b).argmin()
  print(t,round(a.min()),round((a+b).min()),round(a[0]+b[0]),R[i])
