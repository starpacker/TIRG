"""All momenta in box integer units. Exact derivatives by labeled permutations."""
from itertools import product,permutations
from fractions import Fraction as F
from collections import Counter,defaultdict
def s(*k):return tuple(map(sum,zip(*k)))
def n(k):return tuple(-u for u in k)
def dot(k,l):return 9*sum(a*b for a,b in zip(k,l))
def t(k):return dot(k,k)
K={k for k in product(range(-3,4),repeat=3) if t(k)<=81}
o=(0,0,0)
p,q,r=[(1,j,0) for j in range(3)]
def diag(u):return (u,n(u),u,n(u))
def Hess(L,i,j):
 # -1/144 times square of projected cube
 if s(*L,i,j)!=o:return F(0)
 return -F(sum(s(*v[:3]) in K for v in permutations((*L,i,j))),144)
def drift(L,i):
 if s(*L,i)!=o:return F(0)
 return -F(sum(dot(*v[:2]) for v in permutations((*L,i)) if s(*v[:2]) in K),600)
def a(u):return Hess(diag(u),o,o)
def b(u):return drift(diag(u),o)
def assoc(i,j,k):
 # gamma(i,gamma(j,k))-gamma(j,gamma(i,k))
 return a(k)*(a(j)*b(i)-a(i)*b(j))
def curve(i,j):return F(t(i)-t(j),50)
def coef(u,v,w,i,j,l):
 k=s(i,j)
 assert k in K and s(*l)==n(k)
 return assoc(u,v,w)*Hess(l,o,k)*curve(i,j)
if __name__=='__main__':
 for i in (p,q,r):
  assert a(i)==-F(8*(72+18*(s(i,i) in K)),144)
  assert b(i)==F(4*t(i)*(12-6*(s(i,i) in K)),600)
  print(i,'zero Hessian, linear, ratio',a(i),b(i),b(i)/a(i))
  print('diagonal multiplicity',Counter(Hess(diag(i),u,n(u)) for u in K))
 for i,j in [(p,n(q)),(p,n(r)),(q,n(r)),(p,q),(p,r)]:
  k=s(i,j)
  l=(n(i),n(j),p,n(p))
  v=coef(p,q,p,i,j,l)
  print('momenta',i,j,'hidden',k,'factors',assoc(p,q,p),Hess(l,o,k),curve(i,j),'answer',v)
  assert v!=0
 print('main',coef(p,q,p,p,n(q),(n(p),q,p,n(p))))
