from fractions import Fraction as R
h=R(1,1000)
x=h
b=h*R(228,100)
def G(x):return x+x**3/6
def H(x):return x*x/2+x**4/24
def A(x,y):
 y=R(y)
 u=H(x)-H(y)+((y-x+h*G(x))**2-(x-y+h*G(y))**2)/(4*h)
 assert u==(y-x)**3*(x+y)/24+h*(G(x)**2-G(y)**2)/4
 return u
for y in [b,-b,0]:
 print(y,*[str(A(x,y+s*b)) for s in (0,1,-1)])
assert A(x,b)<0 and A(x,-b)<0 and A(x,0)>0
import numpy as np
from pathlib import Path
here=Path(__file__).resolve().parent
for j in range(8):
 p=np.load(here.parent/'research027'/('movie%d.npz'%j))
 z=np.load(here/('base%d.npz'%j))
 a=R(0)
 margins=[]
 for n,t in enumerate(p['take'][:64]):
  c=a+h*(R(228,100)-R(268,100)*a)
  assert abs(a-R(z['a'][n]))<R(1,10**15) and abs(c-R(z['b'][n]))<R(1,10**15)
  if t:a=c
  else:
   for s in (-1,0,1):
    u=R(z['x'][n])+s*a
    v=R(z['y'][n])+s*c
    margins.append(-sum(R(w)*u**i*v**k for (i,k),w in np.ndenumerate(p['A'][n]) if w))
 assert min(margins)>R(1,1000)
 print(j,len(margins)//3,float(min(margins)))
