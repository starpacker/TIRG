import numpy as np
a=2.28/2.68*(1-.99732**np.arange(64))
c=a[-1]/2
for pts in [[c,.38,1,2.2],[c,.55,1.45,2.7,4],[c,.48,.98,1.65,2.4],[c,.6,1.6,2.8,4.2,6.0]]:
 p=np.r_[pts,-np.array(pts)]
 w=np.array([np.prod((a[:,None]-c-np.delete(p,i))/(x-np.delete(p,i)),axis=1) for i,x in enumerate(p)]).T
 print(pts,np.max(abs(w).sum(1)),np.max(abs(w)@abs(c+p)-a))
 for R in (5,10,15,20,30):
  x=7+R+.1
  y=x+.001*(300+R+11.1*x**3/6+16+16)+2
  B=(x+y)**4/24+.00025*((82*x+x**3/6)**2+(82*y+y**3/6)**2)
  print(R,2*B*np.max(abs(np.prod(a[:,None]-c-p,axis=1)))/np.prod(R**2-np.array(pts)**2)*R/(R-c))
