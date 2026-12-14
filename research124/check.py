from itertools import product
import sympy as s
K={v for v in product(range(-3,4),repeat=3) if sum(a*a for a in v)<=9}
def dot(i,j):return 9*sum(x*y for x,y in zip(i,j))
def add(i,j):return tuple(x+y for x,y in zip(i,j))
def scale(a,u):return {i:a*x for i,x in u.items()}
def mul(u,v,g=False):
 w={}
 for i,x in u.items():
  for j,y in v.items():
   r=add(i,j)
   w[r]=w.get(r,0)+x*y*(-dot(i,j) if g else 1)
 return w
def pr(u):return {i:s.simplify(x) for i,x in u.items() if i in K and x!=0}
def cos(x,y):return {(x,y,0):s.Rational(1,2),(-x,-y,0):s.Rational(1,2)}
def pair(u,v):return s.simplify(mul(u,v).get((0,0,0),0))
o=(0,0,0);one={o:s.Integer(1)}
e=scale(s.sqrt(2),cos(1,1));c=cos(2,2)
i=scale(s.sqrt(2),cos(1,0));j=scale(s.sqrt(2),cos(1,2))
e2=mul(e,e)
F=pr(mul(e,e,True))
assert pr(mul(e2,e))==scale(s.Rational(3,2),e)
H=lambda w:scale(s.Rational(1,2),pr(mul(e2,w)))
basis=[one,c]
G=s.diag(1,s.Rational(1,2))
A=G.inv()*s.Matrix([[pair(u,H(v)) for v in basis] for u in basis])
d=G.inv()*s.Matrix([pair(H(u),F)+pair(e,pr(mul(e,u,True)))/2 for u in basis])
p=(A+s.eye(2)/2).inv()*d
response=(G*A.inv()*p)[1]
curl=4*(pair(j,mul(i,c,True))-pair(i,mul(j,c,True)))/pair(c,c)
print('modes',len(K),'H',A,'d5',d,'grad',p,'response',response,'curl',curl,'area',curl*response)
assert response==36 and curl==-144
