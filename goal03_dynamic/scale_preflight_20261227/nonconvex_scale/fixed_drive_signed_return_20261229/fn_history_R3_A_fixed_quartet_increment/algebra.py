"""Exact polynomial identities for labelled quartet, repeated legs allowed."""
import sympy as s
from itertools import combinations
from functools import reduce
from operator import mul
prod=lambda a:reduce(mul,a,s.Integer(1))
x=s.symbols('x0:4');y=s.symbols('y0:4');G0,Gh=s.symbols('G0 Gh')
m=[(u+v)/2 for u,v in zip(x,y)];d=[v-u for u,v in zip(x,y)]
P0=prod(x);Ph=prod(y);PM=prod(m)
A=sum(y[i]*prod(x[j]for j in range(4)if j!=i) for i in range(4))
B=sum(x[i]*prod(y[j]for j in range(4)if j!=i) for i in range(4))
C3=sum(m[i]*prod(d[j]for j in range(4)if j!=i)for i in range(4))
Q2=sum(d[i]*d[j]*prod(m[k]for k in range(4)if k not in (i,j))for i,j in combinations(range(4),2))
Q4=prod(d)
assert s.expand(A-B+2*(Ph-P0)-C3)==0
assert s.expand(A+B-8*PM+Q4/2)==0
assert s.expand(P0+Ph-2*PM-Q2/2-Q4/8)==0
assert s.expand(G0*A-Gh*B- (G0+Gh)/2*C3 -(Gh-G0)*(-2*PM+Q2/2+3*Q4/8) +2*(Gh*Ph-G0*P0))==0
# third generator expansion on labelled triple with Γ(x_i,x_j)=0:
# use complex-conjugate independent formal variables z (paired bilinear derivative).
# Choose arbitrary quadratic drift indexed both x,z, verify expression for every omitted leg.
z=s.symbols('z0:4');xi=s.symbols('u0:4')
b=[x[i]*z[(i+1)%4]+x[(i+2)%4]**2+z[i]*z[(i+1)%4] for i in range(4)]
c=[z[i]*x[(i+1)%4]+z[(i+2)%4]**2 for i in range(4)]
def L(f):
 return s.expand(sum(b[i]*s.diff(f,x[i])+c[i]*s.diff(f,z[i])+2*s.diff(f,x[i],z[i])for i in range(4)))
for l in range(4):
 I=[i for i in range(4)if i!=l]
 f=xi[l]*prod(x[i]-xi[i] for i in I)
 for order in range(1,4):
  f=L(f)
  if order<3: assert s.expand(f.subs(dict(zip(x,xi))))==0
 expected=6*xi[l]*prod(b[i]for i in I)+6*xi[l]*sum(b[k]*s.diff(b[i],z[j])for i in I for j in I if i!=j for k in I if k not in (i,j))+8*xi[l]*sum(s.diff(b[i],z[j],z[k])for i in I for j,k in [tuple(t for t in I if t!=i)])
 assert s.expand((f-expected).subs(dict(zip(x,xi))))==0
print('PASS exact symbolic quartic gate identities and all four third generator expansions')
