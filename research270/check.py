from pathlib import Path
import numpy as np,itertools
from mpmath import iv
from fractions import Fraction as Q
iv.dps=35
R=iv.mpf
z=np.load(Path(__file__).with_name('trial.npz'))
G=z['gram']
assert G.shape==(16,4,21,21)
assert np.all(np.isfinite(G))
assert (z['cost'].sum(0)<[1e-17,.02,2.1,.1]).all()
assert (abs(z['static'][1:])<[1e-15,.000004,.003,.02,2.1,5.1e-10]).all()
assert z['static'][0]<-1.46649e-6
def eq(x):
 return x-sum(1/(1+x+9*k) for k in (sum(i*i for i in p) for p in itertools.product(range(-3,4),repeat=3)) if k<=9)/2
assert eq(Q('1.670105867352486'))<0<eq(Q('1.670105867352489'))
assert iv.exp(R('1.670106')**2/2)<R('4.034')
def upper(g):
 a=[R(0)]*41
 for i,j in np.ndindex(21,21):
  a[i+j]+=R(float(g[i,j]))+R('1e-8')*iv.sqrt(R(float(g[i,i]))*R(float(g[j,j])))+R('1e-80')
 return a
M=64
mom=[[(R((j+1)**k-j**k)/(k*M**(k-1))) for k in range(1,42)] for j in range(M)]
total=R(0)
for l,gs in enumerate(G):
 coeff=[upper(g) for g in gs]
 for j,w in enumerate(mom):
  A,Ap,B,L=[sum(x*y for x,y in zip(v,w)) for v in coeff]
  H=A+B+2*iv.sqrt(B*Ap)
  s=R(16*M-l*M-j)/(250*M)
  b=8*s
  d=R('.002')*iv.sqrt(R('76.954'))*(iv.exp(45*s)-iv.exp(24*s))/21
  total+=iv.sqrt(H*(iv.exp(b)-iv.exp(-b))/2)+iv.sqrt(L*((iv.exp(b)+iv.exp(-b))/2-1))+iv.sqrt(d*(H+L))
total*=R('4.034')/(250*M)
print('dynamic',total)
print('margin',R('1.46649e-6')-total-R('2.1e-9')-R('5e-9'))
assert total<R('1.368e-6')
assert R('1.46649e-6')-total-R('2.1e-9')-R('5e-9')>R('9e-8')
v=R('.000224')
u=iv.sqrt(1+R('.471')**2)*R('4.034')*iv.sqrt(24)/R('47.67')**2
assert u+4*v*iv.sqrt(u)+2*v*v<R('.01')
assert 2*R('9e-8')**2/R('.02')>R('8e-13')
print('power gap > 9e-8, continuous startup KL > 8e-13 (conditional)')
