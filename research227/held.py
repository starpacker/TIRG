from pathlib import Path
import numpy as np
from fractions import Fraction as F
from math import factorial,prod
here=Path(__file__).resolve().parent
q=[1+9*(i*i+j*j+k*k) for i in range(-3,4) for j in range(-3,4) for k in range(-3,4) if i*i+j*j+k*k<=9]
assert sum(F(1,i) for i in q)<F('4.168')
v=F('4.168')
tr=sum(x**3 for x in q)+F('1.5')*sum(x*x for x in q)*v+F('.75')*sum(q)*3*v*v+F(123,8)*15*v**3
A=tr/2+F(5,6)*7009*v
print('a2',float(A))
assert A<4*2050**2
# sqrt(pi) D >= -4 sqrt(45) max_grid |X| ||F||^2
p=np.array([273,90,4],dtype=object)
t=np.convolve(np.convolve(p,p),[12,F('2.05')])*F(27)
assert t[0]<25000000
tail=F(3,10**5)*sum(t[i]*factorial(i)/F('3.9')**i for i in range(1,len(t)))
print(t,float(tail))
z=np.load(here/'moments.npy')
assert z.shape==(393216,7)
z=z[4096:]
x=z[:,0]+z[:,1]-z[:,2]
clipped=np.maximum(-t[0],x).astype(float)
print('raw',x.mean(),x.std(),x.min(),x.max())
lo=25e6*np.expm1((np.log1p(clipped/25e6).sum()+np.log(.0005))/len(x))
print('lo',lo,lo-float(tail),(lo-float(tail))/np.sqrt(np.pi))
print('coef',3/16/50**4*((lo-float(tail))/np.sqrt(np.pi))**2/2050)
assert lo-float(tail)>39110
assert 39110**2*7>22060**2*22
assert F(3,16*50**4)*22060**2/2050>F('.00712')
M4=960*11**4*prod(range(123,139,2))
print('crude deterministic upper',3/16/50**4*2*np.sqrt(M4*float(A)))
