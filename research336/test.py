from mpmath import iv
import numpy as np
from pathlib import Path
root=Path(__file__).resolve().parents[1]
iv.dps=34
R=iv.mpf
def F(x):return x*iv.log((1+x)/(1-x))
def D(x):return iv.log((1+x)/(1-x))+2*x/(1-x*x)
for q,c,s in [(R(0),R('2.20'),83),(R('.25'),R('3.24'),172)]:
 h=R('.5');b=R('.999')
 print((F(q+h)-F(q)-h*D(q))/h**2)
 assert c*h*h>F(q+h)-F(q)-h*D(q)
 assert c*h*h+s*(b-q-h)>41+R('1.25')*D(q)
 assert s>c
p=np.load(root/'research316/weights.npy')[0].mean(0)
H=np.load(root/'research335/data.npy')[:,-1,1,1].sum(1)
H0=np.load(root/'research335/data.npy')[:,-1,1,1,0]
print('guard range',max(abs(H)/p))
for a in [H0,H]:
 t=abs(a)/p
 u=p*np.where(t<=.5,2.2*t*t,.55+83*(t-.5))
 print(np.mean(u),np.max(u))
 print('unweighted loss',np.mean(u/p))
