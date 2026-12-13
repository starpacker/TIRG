from algebra import *
import sympy as sp
from pump import P,d
t=sp.Symbol('t')
h=[0,1,0,1,0];a=[0,-F(1,8),1,-F(1,8),0];b=[0,1,0,-1,0]
def wedge(a,b):return sum(a[j]*b[j+1]-a[j+1]*b[j] for j in range(4))
def moment(*v):
 return sum(sp.integrate(sp.prod((1-t)*x[j]+t*x[j+1] for x in v),(t,0,1)) for j in range(4))
print('weighted profiles',moment(h,h,h,a),moment(h,h,h,b),moment(h,h,h,h))
print('wedge',wedge(a,b),wedge(h,a),wedge(h,b))
assert moment(h,h,h,a)==moment(h,h,h,b)==0
assert moment(h,h,h,h)==F(4,5)
assert wedge(a,b)==-2 and wedge(h,a)==0 and wedge(h,b)==0
# momentum support of all terms linear in hidden variables
for k in [p,r]:
 print('four q plus one offset',k,{s(*v,k) for v in product([q,n(q)],repeat=4)}&K)
 assert not (({s(*v,k) for v in product([q,n(q)],repeat=4)}&K)-{p,q,r,n(p),n(q),n(r)})
ans=sp.Rational(1,2)*wedge(a,b)*2*2*curve(p,r)*(P.inv()*d)[1]
print('coefficient after raw odd density difference',ans)
assert ans==F(1296,625)
