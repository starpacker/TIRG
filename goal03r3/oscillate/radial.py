import numpy as np
def solve(ds=.5):
 s=np.arange(0,200,ds);u=s[:,None]
 J=lambda w,s:250*np.maximum(.001*w**3/6-.999*w-s,0)**2
 Ex=u**4/24+41*u*u; Ey=s**4/24
 gap=np.sqrt(.001)*5.74*u*u/2
 D=np.maximum(250*np.maximum(.000165*u**3-1.10*u-s,0)**2,np.maximum(np.sqrt(np.maximum(J(s,u)+Ey-Ex,0))-gap,0)**2)
 value=Ey.copy()
 for i in range(64):value=np.minimum(value,(value[:,None]+D).min(0))
 for t in [95,100,105,110,115,120,125,130,135,140,145,150]:
  Y=.0625*t**4+23*t*t
  B=250*np.maximum(.00025*t**3-.954*t-u,0)**2+Y-Ex
  A=np.maximum(np.sqrt(np.maximum(B,0))-gap,0)**2
  D1=250*np.maximum(.000165*u**3-1.10*u-t,0)**2
  v=(np.maximum(D1,A)+value[:,None])[:,0]
  print(t,s[v.argmin()],v.min()/Y,value[round(t/ds)]/(t**4/24))
if __name__=='__main__':solve()
