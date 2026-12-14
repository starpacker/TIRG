from pathlib import Path
import numpy as np,math
root=Path(__file__).resolve().parents[1]
load=lambda x:np.load(root/x)
fac=math.factorial
def product(B):
 out=np.zeros((11,512))
 for i,x in enumerate(B):
  for j,y in enumerate(B):
   for k in range(min(i,j)+1):
    n=i+j-2*k
    if n>=3:
     c=math.comb(i,k)*math.comb(j,k)*fac(k)*math.sqrt(fac(n)/fac(i)/fac(j))
     out[n]+=c*x*y/2
 return out
a,b=np.sqrt(load('research298/data.npy')[2:])
r=abs(load('research289/source.npy')[:,:3].sum(1))*1e-5
h=load('research296/low.npy')[:,1]
w,x,y=load('research295/data.npy').T
v=product([r,a,h,w+.004188430,x,y])
f2=7.211781*np.sqrt(2e-7)
v+=product([b,b,f2])
A=load('research293/data.npy')[:,4]**.5
print(np.mean(v,1))
price=np.linalg.norm(v,axis=0)*A
print(np.mean(price**2)**.5,np.quantile(price,[.1,.5,.9]))
np.save(root/'research301/high.npy',v)
