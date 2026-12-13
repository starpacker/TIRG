import numpy as np
exec(open('wing.py').read().split('n=48;')[0])
M=sum((q-1)/(q+T/2) for q in qs)*.02
print(M)
def opt(j,src=1.96):
 x=np.linspace(.7,.999999,5000)
 q=(1-x**j)/(1-x)
 z=(1-x*x)*q*q/j
 best=(1e3,)
 for t in np.arange(.85,2.21,.01):
  if min(t-z)<=0:continue
  R=max(q*q*t/(t-z))*(src*.001)**2
  A=t*j*.0005
  u=2*t*j*.001883
  b=A*M/(A+R)
  v=u-A*b*M
  if v<best[0]:best=(v,b,t,R,u)
 return best
for j in [1,2,5,10,20,32,40,48,64]:
 print(j,opt(j),2*.001883*j*.816)
