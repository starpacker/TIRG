"""Rational verification of the forcing norm in a displaced Gaussian reference."""
from itertools import product
from collections import Counter
from fractions import Fraction as F
from math import factorial
b=F('.824');r=F('2.974')
P=list(product(range(-3,4),repeat=3))
K={x:9*sum(i*i for i in x) for x in P if sum(i*i for i in x)<=9}
def tables():
 # Convolve ordered pairs grouped by their total momentum and shell indices.
 T={}
 for x,i in K.items():
  for y,j in K.items():
   z=tuple(u+v for u,v in zip(x,y))
   T.setdefault(z,Counter())[i,j]+=1
 G3=Counter()
 G4=Counter()
 for z,count in T.items():
  for (i,j),c in count.items():
   if z in K:G3[i,j,K[z]]+=c
   for (k,l),d in count.items():G4[i,j,k,l]+=c*d
 return G3,G4
def force(r,b,tabs,ratio=F(1)):
 # metric a_i=1 for index zero and ratio*K_i otherwise.
 q=lambda i:i+r
 a=lambda i:ratio*i if i else F(1)
 V=sum(1/q(i) for i in K.values())
 A=sum(i/q(i) for i in K.values())
 c=A/50-b*(1+V/2)-b**3/6
 l=r-1-(V+b*b)/2
 M=[c*c+l*l/r,l*l*sum(1/(i*q(i)) for i in K.values() if i)]
 R=M[:]
 obs=[]
 for n,T in enumerate(tabs,2):
  E=[F(),F()];U=[F(),F()]
  for t,count in T.items():
   w=[F(sum(t)-2*i,100)-b/2 if n==2 else -F(1,6) for i in t]
   shift=sum(q(i)*v for i,v in zip(t,w))/sum(a(i)*q(i) for i in t)
   idx=1 if t[0] else 0
   f=F(count*factorial(n),t[0] or 1)
   for i in t[1:]:f/=q(i)
   E[idx]+=f*(a(t[0])*shift)**2
   U[idx]+=f*w[0]**2
  obs.append((U,E))
  for i in (0,1):
   M[i]+=E[i];R[i]+=U[i]
 return R,M,obs
def verify():
 T=tables()
 print('ordered tuple counts',*[sum(t.values()) for t in T])
 for a in [F('.25'),F('.5'),F(1),F(2)]:
  y,z,parts=force(r,b,T,a)
  print('ratio',float(a),'raw',*[float(t)**.5 for t in y],'projected',*[float(t)**.5 for t in z])
  print('RMS raw, projected',float(sum(y))**.5,float(sum(z))**.5)
 return T
if __name__=='__main__':verify()
