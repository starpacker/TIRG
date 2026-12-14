from pathlib import Path
import numpy as np,itertools
from mpmath import iv
from fractions import Fraction as Q
iv.dps=35
R=iv.mpf
z=np.load(Path(__file__).resolve().parents[1]/'research270/trial.npz')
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
  b=R("8.82")*s
  d=R('.002')*iv.sqrt(R('978'))*(iv.exp(45*s)-iv.exp(R("26.46")*s))/R("18.54")
  sh=(iv.exp(b)-iv.exp(-b))/2
  ch=(iv.exp(b)+iv.exp(-b))/2
  o=sh-R('.569')*(sh+b*iv.exp(-b))/2
  e=ch-1-R('.569')*(sh-b*iv.exp(-b))/2
  total+=iv.sqrt(H*o)+iv.sqrt(L*e)+iv.sqrt(d*(H+L))
total*=R('4.034')/(250*M)
print('dynamic',total)
print('margin',R('1.46649e-6')-total-R('2.1e-9')-R('5e-9'))
v=R('.000224')
u=(2+R('.55')*iv.sqrt(24))/46**2
den=u+4*v*iv.sqrt(u)+2*v*v
gap=R('1.46649e-6')-total-R('7.1e-9')
print(den,gap**2/den)

b=R('8.82')*R('.064')
d=iv.sqrt(R('.002')*iv.sqrt(978)*(iv.exp(R('2.88'))-iv.exp(3*b))/R('18.54'))
sh=(iv.exp(b)-iv.exp(-b))/2
ch=(iv.exp(b)+iv.exp(-b))/2
ev=iv.sqrt(ch-1-R('.569')*(sh-b*iv.exp(-b))/2)+d
od=iv.sqrt(sh-R('.569')*(sh+b*iv.exp(-b))/2)+d
print('parity',ev,od)

assert ev<R('.55') and ev**2+od**2<1
assert gap>R('2.60e-7') and gap**2/den>R('2.99e-11')
