"""Exact rational small-chain audit of the finite-preparation weak-score identities.
Toy negative control only; no physical simulation or acquisitions."""
from fractions import Fraction as F
from itertools import product
P=[[F(1,2),F(1,3),F(1,6)],[F(1,3),F(1,2),F(1,6)],[F(1,6),F(1,6),F(2,3)]]
# derivative of stochastic kernel, including self-loop derivative, not necessarily reversible
Q=[[F(-1,10),F(1,8),F(-1,40)],[F(-1,9),F(1,12),F(1,36)],[F(1,20),F(-1,10),F(1,20)]]
n=3;T=4;N=6
assert all(sum(q)==0 for q in Q)
ell=[[Q[x][y]/P[x][y]for y in range(n)]for x in range(n)]
b=[sum(Q[x][y]for x in range(n))for y in range(n)]
def mat(v):return [sum(P[x][y]*v[y]for y in range(n))for x in range(n)]
def inner(v,w):return sum(x*y for x,y in zip(v,w))/n
def edge(f):return sum(P[x][y]*f(x,y)for x,y in product(range(n),repeat=2))/n
eta=[F(0)]*n;res=b[:]
for _ in range(N):
 eta=[x+y for x,y in zip(eta,res)];res=mat(res)
a=lambda x,y:ell[x][y]-ell[y][x]+eta[x]-eta[y]
M=lambda x,y:a(x,y)+res[x]
assert all(sum(P[x][y]*M(x,y)for y in range(n))==0 for x in range(n))
EA2=edge(lambda x,y:a(x,y)**2)
price=edge(lambda x,y:(ell[x][y]-ell[y][x])**2)-2*inner(eta,b)-2*inner(eta,res)
assert EA2==price
assert edge(lambda x,y:M(x,y)**2)==EA2-inner(res,res)
m2=F(0);odd2=F(0)
for xs in product(range(n),repeat=T+1):
 p=F(1,n)
 for x,y in zip(xs,xs[1:]):p*=P[x][y]
 h=eta[xs[0]]+sum(ell[x][y]for x,y in zip(xs,xs[1:]))
 hr=eta[xs[-1]]+sum(ell[y][x]for x,y in zip(xs,xs[1:]))
 m=sum(M(x,y)for x,y in zip(xs,xs[1:]))
 assert h-hr==m-sum(res[x]for x in xs[:-1])
 m2+=p*m*m;odd2+=p*(h-hr)**2
assert m2==T*edge(lambda x,y:M(x,y)**2)
print('rational identities: PASS; 243 trajectories; raw edge price',float(edge(lambda x,y:(ell[x][y]-ell[y][x])**2)),'gradient corrected',float(EA2),'martingale',float(m2),'odd variance',float(odd2))
