import numpy as np
def audit(r,s):
 t=np.arange(0,r,.00001)
 P=np.minimum(5.08e-7/(5.08e-7+np.maximum(t-.001898,0)**2),np.exp(-np.maximum((t*1e7)**.25-12.4,0)**2/12.6))
 w=np.log(1+(np.exp(s*(t+.00001))-np.exp(s*t))@P)/s
 b=((r*1e7)**.25-12.4)**2/12.6
 D=0;u=0
 for j in range(113):
  n=min(j,64)
  R=(np.sqrt(b-np.log(j+1))-np.sqrt(r*n))**2
  H=(np.sqrt(r*n)+np.sqrt(R))**2
  bad=np.exp(-R)*(.00365+.078732*(H+np.log(j+1)))*(1+.078732)**n
  v=D/s+w
  if j<64:D+=v
  u+=(v+bad)*((j<64)+(j>=49))
 print(r,s,w,D,u,b,R)
for r in [.2,.3,.4,.5,.6,.7]:
 for s in [100,125,150]:audit(r,s)
