from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
load=lambda x:np.load(root/x)
v=load('research296/low.npy')[:,1]
w,x,y=load('research295/data.npy').T
t=w+.004188430
J=load('research291/data.npy')[:,3]
cost=J*(3**.5*v*w+2*t*x+5**.5*x*y)
m=load('research298/data.npy')[0]
z=load('research299/data.npy').sum(1)
a=load('research291/data.npy')[:,0]
for q in [cost,z,a*m,a*m+z]:
 print(q.mean(),np.mean(q*q)**.5,np.quantile(q,[.1,.5,.9]))
