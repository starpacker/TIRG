import sympy as s
from itertools import product
from collections import defaultdict
import sys
vertex=sys.argv[1] if len(sys.argv)>1 else 'J'
R=int(sys.argv[2]) if len(sys.argv)>2 else 4
Ret={p for p in product(range(-R,R+1),repeat=2) if sum(t*t for t in p)<=R*R}
O={p for p in Ret if p[0]%2==0}; E=Ret-O
ob=sorted(p for p in O if p==(0,0) or p>tuple(-x for x in p)); eb=sorted(p for p in E if p>tuple(-x for x in p))
def cos(p):return {p:s.Rational(1,2),tuple(-t for t in p):s.Rational(1,2)} if p!=(0,0) else {p:s.S.One}
def add(*args):
 d=defaultdict(lambda:s.S.Zero)
 for x in args:
  for p,v in x.items():d[p]+=v
 return dict(d)
def sc(a,c):return {p:c*v for p,v in a.items()}
def mul(a,b,fac=lambda p,q:1):
 d=defaultdict(lambda:s.S.Zero)
 for p,v in a.items():
  for q,w in b.items():d[tuple(x+y for x,y in zip(p,q))]+=v*w*fac(p,q)
 return dict(d)
def proj(a,S=Ret):return {p:s.expand(v) for p,v in a.items() if p in S}
def dot(p,q):return sum(i*j for i,j in zip(p,q))
def K(a):return {p:9*dot(p,p)*v for p,v in a.items()}
def vec(a,basis):return s.Matrix([a.get(p,0)*(1 if p==(0,0) else 2) for p in basis])
def dic(v,basis):return add(*(sc(cos(p),v[i]) for i,p in enumerate(basis)))
def integ(a,b):return s.expand(mul(a,b).get((0,0),0))
def HM(phi,basis): return s.Matrix.hstack(*(vec(proj(sc(mul(mul(phi,phi),cos(p)),3)),basis) for p in basis))
def G(phi):return proj(mul(mul(phi,phi),phi))
def beta(phi):
 v=proj(mul(phi,phi,lambda p,q:-9*dot(p,q)),O); j=proj(sc(mul(phi,K(phi)),-2),O)
 return v if vertex=='beta' else j if vertex=='J' else add(sc(v,-1),sc(j,-1))
def DBt(phi,g):
 v=proj(mul(g,phi,lambda p,q:18*dot(tuple(i+j for i,j in zip(p,q)),q)),O)
 j=proj(sc(add(mul(g,K(phi)),K(mul(g,phi))),-2),O)
 return v if vertex=='beta' else j if vertex=='J' else add(sc(v,-1),sc(j,-1))
def DB(phi,w):
 v=proj(mul(phi,w,lambda p,q:-18*dot(p,q))); j=proj(sc(add(mul(w,K(phi)),mul(phi,K(w))),-2))
 return v if vertex=='beta' else j if vertex=='J' else add(sc(v,-1),sc(j,-1))
def rd(phi):
 return vec(add(proj(sc(mul(mul(phi,phi),beta(phi)),3),O),DBt(phi,G(phi))),ob)
def deriv(v,x,n=1):return v.applyfunc(lambda p:s.expand(p).coeff(x,n))
x,y=s.symbols('x y'); c=cos((1,2)); b=cos((1,1))
HO=HM(c,ob); HE=HM(c,eb); n=len(ob); m=len(eb); alpha=s.Rational(3,4); I=s.eye(n)
d0=(HO+2*alpha*I).inv()*rd(c)
# first full directional derivative P with blocks
RHS=[]
for k in eb:
 f=add(c,sc(cos(k),x))
 RHS.append(deriv(rd(f),x)-deriv(HM(f,ob),x)*d0)
mat=s.kronecker_product(s.eye(m),HO+alpha*I)+s.kronecker_product(HE.T,I)
Pflat=mat.inv(method='DM')*s.Matrix.vstack(*RHS)
P=s.Matrix.hstack(*(Pflat[i*n:(i+1)*n,0] for i in range(m)))
assert P*(HE)+(HO+alpha*I)*P==s.Matrix.hstack(*RHS)

# Original B graph, visible e=(0,1), b=(1,1), c=(1,2).
full=sorted(ob+eb); vis=[full.index(k) for k in [(0,1),(1,1),(1,2)]]; hid=[i for i in range(len(full)) if i not in vis]
Hfull=HM(c,full); Hhh=Hfull.extract(hid,hid)
def tangent(k):
 v=vec(cos(k),full); hv=-Hhh.inv()*Hfull.extract(hid,[full.index(k)])
 for i,j in enumerate(hid):v[j]=hv[i]
 assert (Hfull*v).extract(hid,[0])==s.zeros(len(hid),1)
 return v
kb=tangent((1,1)); ke=tangent((0,1))
kbf=dic(kb,full); kef=dic(ke,full)
mixed_source=vec(proj(sc(mul(c,mul(kbf,kef)),6)),full)
ybe=s.zeros(len(full),1); hv=-Hhh.inv()*mixed_source.extract(hid,[0])
for i,j in enumerate(hid):ybe[j]=hv[i]
assert (Hfull*ybe+mixed_source).extract(hid,[0])==s.zeros(len(hid),1)
Dterm=integ(dic(P*vec(kbf,eb),ob),kef)
Gterm=integ(dic(d0,ob),dic(ybe,full))
C=s.simplify(Dterm+Gterm)
print('R',R,vertex,'kb',[(full[i],v) for i,v in enumerate(kb) if v],'ke',[(full[i],v) for i,v in enumerate(ke) if v])
print('ybe',[(full[i],v) for i,v in enumerate(ybe) if v])
print('Dterm',Dterm,'Gterm',Gterm,'S mixed unnorm',C,'normalized',2*s.sqrt(2)*C)
for p in ob:
 test=cos(p)
 assert s.expand(integ(G(c),DB(c,test))-integ(DBt(c,G(c)),test))==0
if vertex=='lambda':
 assert d0==vec(beta(c),ob)
 for i,k in enumerate(eb):
  assert P[:,i]==deriv(vec(beta(add(c,sc(cos(k),x))),ob),x)
print('graph first/mixed, Sylvester, adjoints, gradient control PASS')
# leading original projected first weak current derivative along measured b
dbj=vec(DB(c,kbf),ob)-P*vec(kbf,eb)
Cj=s.simplify(dbj[ob.index((0,1))])
print('current e derivative unnorm',Cj,'normalized',s.sqrt(2)*Cj)
if vertex=='lambda': assert Cj==0
