import numpy as np
def opt(s,u):
 a,b=np.meshgrid(np.arange(.20,.56,.002),np.arange(.2,.72,.002))
 h=.001
 C,D,E=a**3/6+a*(b*b+u*u)/2,b*(a*a+u*u)/2+b**3/4,u*(a*a+b*b)/2+u**3/4
 f=81*b*b+45*u*u
 gain=.01*f*(h*C*s-a/s)-1e-7*f**2
 U=a**4+6*a*a*(b*b+u*u)+1.5*(b**4+u**4)+6*b*b*u*u
 J=(h*C-.999*a/s**2)**2+(h*D-.918*b/s**2)**2+(h*E-(1+.954*u)/s**2)**2
 forward=(1/64000-J/.004)*s*s-U/24-(.5*a*a+41*b*b+23*u*u)/s**2
 c=250*(.00025*s-(.954+u)/s)**2+.0625+23/s**2
 m=gain+forward-s*s/64000+c
 n=gain-250*(a*a+b*b)/s**2
 j=np.argmax(np.minimum(m,n))
 return a.flat[j],b.flat[j],m.flat[j],n.flat[j]
if __name__=='__main__':
 for s in (165,175,185,195,205,215,225,235,245,255,265,275):
  u=np.linspace(.4,1,6001)
  vals=250*(.00025*s-(.954+u)/s)**2+250*np.maximum(0,.0002475*s*u**3-2.65*u/s)**2
  k=vals.argmin()
  x=.954+.00025*s*s-.954*2-s*np.sqrt(vals[k]/250)
  print(s,'second',round(u[k],5),round(x,4))
  for p in (x+.004,x+.04):
   print(' ',round(p,4),np.round(opt(s,p),6))
