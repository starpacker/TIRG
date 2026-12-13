import sympy as p
from itertools import product
K=[v for v in product(range(-3,4),repeat=3) if sum(i*i for i in v)<=9]
assert len(K)==123
k=(1,2,0)
assert max(sum(tuple(v+t*a for v,a in zip(w,k)) in K for t in [-2,2]) for w in K)==1
s,c,h,z,u=p.symbols('s c h z u',positive=True)
def field(t,r):
 H=(46*t*t+r*r)/2+(3*t**4/2+6*t*t*r*r+r**4)/24
 G=(46*t+t**3/4+t*r*r/2,r+t*t*r/2+r**3/6)
 return H,G,45*t*t
def edge(t,r,v,b):
 H,G,F=field(t,r)
 q=v-t+h*G[0];w=b-r+h*G[1]
 return p.expand(H+(q*q+w*w)/(4*h)),p.expand(F*w/2),p.expand(h*F**2/4)
x=s,z/s**2
y=-c*s,u
A,S,L=edge(*x,*y)
B,T,V=edge(*y,*x)
E=edge(s,p.Integer(0),-c*s,p.Integer(0))[0]
assert p.simplify(p.limit(A-E,s,p.oo)-h*z*z/16-(u+h*z/2)**2/(4*h))==0
assert p.limit(B/s**6,s,p.oo)==h*c**6/64
assert p.limit(S/s**4,s,p.oo)==0
target=p.limit((T*T/2-V+L-S*S/2)/s**8,s,p.oo)
assert p.simplify(target.subs(u**2,4*h)-2025*h**3*c**8/8)==0
print('midpoint zero-mode exponent',p.limit(A-E,s,p.oo))
print('second-order difference magnitude',target)
for C in [p.Rational(1,2),p.Rational(3,4)]:
 for H in [p.Rational(1,1000),p.Rational(1,2000)]:
  print(C,H,p.simplify(target.subs(u**2,4*h).subs({c:C,h:H})))
