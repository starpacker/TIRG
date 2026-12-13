"""Exact symmetric hidden Markov comparison. Visible ring with 3 colors and one hidden sign."""
from fractions import Fraction as F
from itertools import product
import numpy as np
from scipy.linalg import eigvals
# observed ring step d in {-1,0,1}. at old hidden sign s, weight 1+lambda*s*a_d,
# new sign r from telegraph kernel with field lambda*b.
# Product hidden signs (s,t) in a replica share d and are independently updated.
a={-1:F(-2,3),0:F(1,6),1:F(1,2)}
b=F(2,5)
def R(s,r,x,rho):
 return (1+r*(rho*s+(1-rho)*x*b))/2
def prob(ds,x,rho):
 f={i:(1+i*x*b)/2 for i in [-1,1]}
 for d in ds:
  f={r:sum(f[s]*(1+x*s*a[d])*R(s,r,x,rho)/3 for s in [-1,1]) for r in [-1,1]}
 return sum(f.values())
def pair(x,y,rho,n):
 S=list(product([-1,1],repeat=2))
 q=[(1+x*s*b)*(1+y*t*b)/4 for s,t in S]
 v=sum(z*z for z in a.values())/3
 A=[[(1+x*y*s*t*v)*R(s,r,x,rho)*R(t,u,y,rho) for r,u in S] for s,t in S]
 for _ in range(n):q=[sum(z*w for z,w in zip(q,col)) for col in zip(*A)]
 return sum(q),max(eigvals(np.array(A,float)).real)
for p in [F(0),F(4,5),F(999,1000),F(1)]:
 x=F(1,4);y=F(1,3);n=4
 m,l=pair(x,y,p,n)
 assert m==3**n*sum(prob(ds,x,p)*prob(ds,y,p) for ds in product(a,repeat=n))
 assert m==pair(-x,y,p,n)[0]==pair(x,-y,p,n)[0]
 assert pair(x,0,p,30)[0]==1
 print('rho',p,'cross moment',float(m))
 for x in [.1,.05,.025,.0125]:
  top=pair(x,x,float(p),0)[1]-1
  print(x,top,top/x**2,top/x**4)
 v=float(sum(z*z for z in a.values())/3)
 if p==1:assert abs(top/x**2-v)<1e-8
 else:
  c=v*float(b)**2+v*v*float(p*p/(1-p*p))
  print('fourth theory',c)
  assert abs(top/x**4-c)<.005*c
