from pathlib import Path
import numpy as np
from fractions import Fraction as F
from math import factorial
root=Path(__file__).resolve().parents[1]
a,b,g,x=np.load(root/'research197/clocks.npy').T
N=len(a)
assert N==393216
assert max(a.max()/.0025,b.max()/.002,g.max()/45,x.max()/12,abs(a-b).max()/.0006)<1
p=F(3,100000)
# allow 50 choices on bad set
assert 50*(1-float(p))**N<.0004
def mul(a,b):return np.convolve(np.array(a,dtype=object),np.array(b,dtype=object))
def excess(y):
 q=mul(y,y)
 return p*sum(q[j]*factorial(j)/F(39,10)**j for j in range(1,len(q)))
# units 1e-7
u=mul([159,90,4],[159,90,4])
v=mul([142,132,12],[142,132,12])
w=u+v
u[0]=25000-4300
v[0]=20000-3700
w[0]=6000+700
for z,c,y in zip([a,b,a-b],[4300,3700,700],[u,v,w]):
 cap=y[0]**2
 t=(z*1e7-c)**2
 assert t.max()<cap
 val=-cap*np.expm1((np.log1p(-t/cap).sum()+np.log(.00005))/N)
 print(val*1e-14,float(excess(y))*1e-14,(val+float(excess(y)))*1e-14)
for z,c,y in [(a,25000,u),(b,20000,v)]:
 loss=p*sum(y[j]*factorial(j)/F(39,10)**j for j in range(1,len(y)))
 print(-c*1e-7*np.expm1((np.log1p(-z*1e7/c).sum()+np.log(.00005))/N)+float(loss)*1e-7)
from mpmath import iv
iv.dps=32
z=iv.mpf('3.9')
assert iv.exp(-z*z/2)*z/(1+z*z)/iv.sqrt(2*iv.pi)>iv.mpf('.00003')
assert 50*iv.exp(-iv.mpf('.00003')*N)<iv.mpf('.0004')
assert 90**2+96**2<132**2
