from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
a=np.loadtxt(root/'research037/residual.csv',delimiter=',')
e=np.loadtxt(root/'research038/results.csv',delimiter=',')
b=np.loadtxt(root/'research033/rows.csv',delimiter=',')
# Reconstruct proposal score variance via 027 tilted log density and replay
import runpy
z=runpy.run_path(str(root/'research020/reflect.py'))
from parity_reference import mix_front,dot,d
rows=[]
for k,(x,Z,U,*_) in enumerate(z['paths']):
 A=np.zeros(4)
 for n in range(64):
  B=A+d*(2.28-2.68*A)
  f,F,H=mix_front(x)
  for s in [-1,1]:
   X=x.copy()
   X[:,0,0,0]+=s*A
   w=mix_front(X)[0]+s*.02*F
   w[:,0,0,0]-=s*(B-A)/d
   t2=d/2*dot(w-f,w-f)
   for i,t in enumerate(np.sqrt(t2)):
    j=4*k+i
    idx=np.where((a[:,0]==j)&(a[:,1]==n)&(a[:,2]==s))[0].item()
    assert np.all(a[idx,:3]==e[idx,:3])
    M,r,l=a[idx,-4:-1]
    mass=min(r,l)
    chi=np.sqrt(np.expm1(t*t))
    Q=M*M*(1+1/mass)
    drift=e[idx,-1]+chi*np.sqrt(Q)
    var=M*M*(np.exp(2*np.sqrt(5)*t)+(1+chi/np.sqrt(l))/mass)
    rows.append([j,n,s,t,e[idx,-1],drift,var])
  y=x+d*f+np.sqrt(2*d)*Z[n]
  m,_,J=mix_front(y)
  flag=U[n]<np.minimum(0,H-J+(dot(y-x-d*f,y-x-d*m)-dot(x-y-d*m,x-y-d*m))/(4*d))
  A=np.where(flag,B,A)
  x=np.where(flag[:,None,None,None],y,x)
p=np.array(rows)
np.savetxt(root/'research039/rows.csv',p,delimiter=',')
for j in range(8):
 v=p[p[:,0]==j]
 print(j,v[:,4:].sum(axis=0)/2)
