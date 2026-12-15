"""Interval verification, filtering BEFORE ordered integration."""
from itertools import permutations
from mpmath import iv
from functools import lru_cache
iv.dps=38
R=iv.mpf
p=[(1,0),(1,2),(-1,-1),(-1,-1)]
def dot(i,j):return sum(a*b for a,b in zip(i,j))
h=R('.004');m=R('2.670105867352688')
q=[m+9*dot(i,i) for i in p]
def calc(ids):
 f=[]
 for i,j in enumerate(ids):
  a=iv.exp(h*q[i])
  f.append({j:1} if j in (0,4) else {j-1:1,j:-(a+1/a),j+1:1})
 @lru_cache(None)
 def K(i,k,j,l,nested):
  z=tuple(a+b for a,b in zip(p[i],p[k]));r=m+9*dot(z,z)
  def response(a,t):
   return [(sum(v*iv.exp(-q[a]*h*(s-t)) for s,v in f[a].items() if s>t),q[a])]
  def cov(a,t):
   return [(v/q[a],b) for v,b in response(a,t)]+[(sum(v*iv.exp(-q[a]*h*(t-s)) for s,v in f[a].items() if s<=t)/q[a],-q[a])]
  def point(a,t):return sum(v for v,b in cov(a,t))
  def prod(X,Y):return [(x*y,a+b) for x,a in X for y,b in Y]
  def J(x):return (iv.exp(h*x)-1)/x
  u=w=A=B=C=0
  for t in range(5):
   B+=u*f[i].get(t,0)*point(k,t)
   if t==4:break
   w+=f[j].get(t,0)*point(l,t)
   outer=prod(response(i,t),cov(k,t))
   inner=prod(cov(j,t) if nested else response(j,t),cov(l,t))
   terms=[(v/(a+r),a) for v,a in inner]
   terms.append((u-sum(x for x,b in terms),-r))
   A+=sum(v*J(a) for v,a in prod(outer,terms) if v!=0)
   C+=w*sum(x*J(a-r) for x,a in outer)
   w*=iv.exp(-h*r)
   u=sum(x*iv.exp(h*a) for x,a in terms)
  return A,B,C
 gg=gp=0
 for i,k,j,l in permutations(range(4)):
  z=tuple(a+b for a,b in zip(p[i],p[k]))
  r=m+9*dot(z,z)
  f1=9*dot(p[k],z);f2=-9*dot(p[l],z)
  a,b,c=K(i,k,j,l,False)
  gg+=4*f1*f2*a/r
  gp-=2*(f2*b+f1*c)/r
  if j<l:
   a,b,c=K(i,k,j,l,True)
   gg-=36*f1*dot(p[j],p[l])*a
   gp+=18*dot(p[j],p[l])*b
 return gg,gp
def odd(row):
 return [(a-b)/2 for a,b in zip(calc(row),calc([4-i for i in row]))]
a,b=odd([0,2,1,1]);c,d=odd([1,0,1,1])
print(a,b,c,d,a*d-b*c)
assert R('3.87e-13')<a*d-b*c<R('3.88e-13')
