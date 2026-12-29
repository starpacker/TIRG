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
# quartic minimizer graph first, second hidden
vis=[eb.index(k) for k in [(1,0),(1,1),(1,2)]]
hid=[i for i in range(m) if i not in vis]
B=vec(b,eb); k1=B.copy()
hh=HE.extract(hid,hid)
v= -hh.inv()*HE.extract(hid,[eb.index((1,1))])
for i,j in enumerate(hid):k1[j]=v[i]
k1f=dic(k1,eb)
k2=s.zeros(m,1); v=-hh.inv()*vec(proj(sc(mul(c,mul(k1f,k1f)),3)),eb).extract(hid,[0])
for i,j in enumerate(hid):k2[j]=v[i]
k2f=dic(k2,eb)
assert (HE*k1).extract(hid,[0])==s.zeros(len(hid),1)
# T solve in closed block of k1; expand reachability
blk={i for i in range(m) if k1[i]!=0}
while True:
 ext=blk|{j for i in blk for j in range(m) if HE[j,i]!=0}
 if ext==blk:break
 blk=ext
blk=sorted(blk); pairs=[(i,j) for i in blk for j in blk if i<=j]; nn=len(pairs)
rr=[]
for i,j in pairs:
 vi=cos(eb[i]); vj=cos(eb[j]); f=add(c,sc(vi,x),sc(vj,y))
 H=HM(f,ob); rr.append(deriv(deriv(rd(f),x),y)-deriv(deriv(H,x),y)*d0-deriv(H,x).subs(y,0)*P[:,j]-deriv(H,y).subs(x,0)*P[:,i]-P*deriv(deriv(vec(G(f),eb),x),y))
Tmat=s.zeros(nn*n)
for a,(i,j) in enumerate(pairs):
 Tmat[a*n:(a+1)*n,a*n:(a+1)*n]+=HO
 for l in blk:
  for pair,cff in [(tuple(sorted((l,j))),HE[l,i]),(tuple(sorted((i,l))),HE[l,j])]:
   k=pairs.index(pair); Tmat[a*n:(a+1)*n,k*n:(k+1)*n]+=cff*I
tflat=Tmat.inv(method='DM')*s.Matrix.vstack(*rr)
Tk=s.zeros(n,1)
for a,(i,j) in enumerate(pairs):
 Tk+=tflat[a*n:(a+1)*n,0]*k1[i]*k1[j]*(1 if i==j else 2)
d1=P*k1; d2=P*k2+Tk/2
# w expansion
phi=add(c,sc(k1f,x),sc(k2f,x*x)); H=HM(phi,ob)
w0=HO.inv()*d0; w1=HO.inv()*(d1-deriv(H,x)*w0); w2=HO.inv()*(d2-deriv(H,x)*w1-deriv(H,x,2)*w0)
w=dic(w0+x*w1+x*x*w2,ob)
# Q grad on E: (HE+alpha) q=-grad [(V-d)·d], account metric diag .5
j0=add(beta(c),sc(dic(d0,ob),-1)); d0f=dic(d0,ob)
qR=s.Matrix([-2*(integ(DB(c,cos(k)),d0f)+integ(add(j0,sc(d0f,-1)),dic(P[:,i],ob))) for i,k in enumerate(eb)])
q=(HE+alpha*s.eye(m)).inv()*qR
# B_c coefficient direct D_c d=2d0+x d1+x² P*k2
dc=dic(2*d0+x*d1+x*x*(P*k2),ob)
val=s.expand(integ(c,DB(phi,w))-integ(dc,w)-x*x*integ(k2f,dic(q,eb)))
print(vertex,'ob',ob,'eb',eb)
print('k1',k1.T,'k2',k2.T,'block', [eb[i] for i in blk])
print('d0',d0.T,'d1',d1.T,'d2',d2.T,'q',q.T)
print('c2 direct (u6 unnorm)',val.coeff(x,2),'normalized u1',12*val.coeff(x,2),'Q graph part',-integ(k2f,dic(q,eb)))
assert (HE*k2+vec(proj(sc(mul(c,mul(k1f,k1f)),3)),eb)).extract(hid,[0])==s.zeros(len(hid),1)
assert Tmat*tflat==s.Matrix.vstack(*rr)
for p in ob:
 test=cos(p)
 assert s.expand(integ(G(phi),DB(phi,test))-integ(DBt(phi,G(phi)),test))==0
if vertex=='lambda':
 for order,dn in enumerate([d0,d1,d2]):
  assert deriv(vec(beta(phi),ob),x,order)==dn
 assert q==s.zeros(m,1)
 assert val.coeff(x,2)==0
print("graph first/second, Sylvester, all adjoints and gradient control PASS")
