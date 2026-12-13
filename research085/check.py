# Shared-sign mixture derivative polynomials at arbitrary fixed L
import sympy as s
u,x,l=s.symbols('u x l')
p=s.exp(u*x-u*u*l)
h=[s.Integer(1),x]
for k in range(2,9):
 h.append(s.expand(x*h[-1]-2*(k-1)*l*h[-2]))
 assert s.expand(s.diff(p,u,k).subs(u,0)-h[k])==0
a,b,r=s.symbols('a b r',positive=True)
P=r+u*u*a
Q=r+u*u*b
c=s.diff((P-Q)*s.log(P/Q)/2,u,4).subs(u,0)/24
assert s.simplify(c-(a-b)**2/(2*r))==0
print('shared score recurrence and fourth-order coefficient verified')
