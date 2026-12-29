import sympy as s
import sys
vertex=sys.argv[1] if len(sys.argv)>1 else "beta"
assert vertex in ("beta","J","lambda")
from itertools import product
from collections import defaultdict
R=3
Ret={p for p in product(range(-R,R+1),repeat=2) if sum(t*t for t in p)<=R*R}
O={p for p in Ret if p[0]%2==0}
basis=sorted(p for p in O if p==(0,0) or p>tuple(-x for x in p))
def cos(p): return {p:s.Rational(1,2),tuple(-t for t in p):s.Rational(1,2)} if p!=(0,0) else {p:s.S.One}
def add(*args):
 d=defaultdict(lambda:s.S.Zero)
 for x in args:
  for p,v in x.items(): d[p]+=v
 return dict(d)
def mul(a,b,fac=lambda p,q:1):
 d=defaultdict(lambda:s.S.Zero)
 for p,v in a.items():
  for q,w in b.items(): d[tuple(x+y for x,y in zip(p,q))]+=v*w*fac(p,q)
 return dict(d)
def sc(a,c):return {p:c*v for p,v in a.items()}
def proj(a,S=Ret):return {p:s.expand(v) for p,v in a.items() if p in S}
def dot(p,q):return sum(i*j for i,j in zip(p,q))
def coeff(a,n):return {p:s.expand(v).coeff(z,n) for p,v in a.items()}
def vec(a):return s.Matrix([a.get(p,0)*(1 if p==(0,0) else 2) for p in basis])
def dic(v):return add(*(sc(cos(p),v[i]) for i,p in enumerate(basis)))
def integ(a,b):return mul(a,b).get((0,0),0)
z=s.Symbol('z')
a=cos((1,0)); b=cos((1,1)); c=cos((1,2))
def Hmat(phi):return s.Matrix.hstack(*(vec(proj(sc(mul(mul(phi,phi),cos(p)),3),O)) for p in basis))
def G(phi):return proj(mul(mul(phi,phi),phi)) # u=6
def K(a):return {p:9*dot(p,p)*v for p,v in a.items()}
def physical_beta(phi):return proj(mul(phi,phi,lambda p,q:-9*dot(p,q)),O)
def pureJ(phi):return proj(sc(mul(phi,K(phi)),-2),O)
def beta(phi):
 return physical_beta(phi) if vertex=="beta" else pureJ(phi) if vertex=="J" else add(sc(physical_beta(phi),-1),sc(pureJ(phi),-1))
def DBt(phi,g):
 v=proj(mul(g,phi,lambda p,q:18*dot(tuple(i+j for i,j in zip(p,q)),q)),O)
 j=proj(sc(add(mul(g,K(phi)),K(mul(g,phi))),-2),O)
 return v if vertex=="beta" else j if vertex=="J" else add(sc(v,-1),sc(j,-1))
def DB(phi,w):
 v=proj(mul(phi,w,lambda p,q:-18*dot(p,q)))
 j=proj(sc(add(mul(w,K(phi)),mul(phi,K(w))),-2))
 return v if vertex=="beta" else j if vertex=="J" else add(sc(v,-1),sc(j,-1))
def rhs(phi):
 g=G(phi); be=beta(phi)
 Hb=proj(sc(mul(mul(phi,phi),be),3),O)
 return vec(add(Hb,DBt(phi,g)))
def exp(dir):
 f=add(c,sc(dir,z)); H=Hmat(f).applyfunc(s.expand); r=rhs(f).applyfunc(s.expand); gg=G(f)
 return H,r,gg
H,r,gg=exp(b); H0=H.subs(z,0); I=s.eye(len(basis)); alpha=2*gg[(1,2)].coeff(z,0)
d0=(H0+2*alpha*I).inv()*r.subs(z,0)
def first(dir,k):
 Hx,rx,gx=exp(dir); gamma=2*gx[k].coeff(z,1)
 return (H0+(alpha+gamma)*I).inv()*(rx.applyfunc(lambda x:x.coeff(z,1))-Hx.applyfunc(lambda x:x.coeff(z,1))*d0)
d1=first(b,(1,1)); da=first(a,(1,0))
H1=H.applyfunc(lambda x:x.coeff(z,1)); H2=H.applyfunc(lambda x:x.coeff(z,2))
gamma_b=2*gg[(1,1)].coeff(z,1); gamma_c=2*gg[(1,2)].coeff(z,2); gamma_a=2*gg[(1,0)].coeff(z,2)
d2=(H0+2*gamma_b*I).inv()*(r.applyfunc(lambda x:x.coeff(z,2))-H1*d1-H2*d0-2*gamma_c*d0-gamma_a*da)
# physical coefficients of H^-1 d
w0=H0.inv()*d0; w1=H0.inv()*(d1-H1*w0); w2=H0.inv()*(d2-H1*w1-H2*w0)
phi=add(c,sc(b,z)); w=dic(w0+z*w1+z*z*w2)
DBw=DB(phi,w)
val=s.expand(integ(c,DBw)-3*integ(mul(phi,c),mul(w,w))) # -1/2 DH[c]= -3 phi c
print('vertex',vertex,'basis',basis,'alpha',alpha,'gammas',gamma_b,gamma_c,gamma_a)
print('d0',d0.T,'d1',d1.T,'da',da.T,'d2',d2.T)
print('beta_c2 unnormalized u6',val.coeff(z,2),'normalized u6',2*val.coeff(z,2),'normalized u1',12*val.coeff(z,2))
# Exact adjoint and gradient-source controls, no sampled state.
for p in basis:
 test=cos(p)
 assert s.expand(integ(G(phi),DB(phi,test))-integ(DBt(phi,G(phi)),test))==0
assert s.expand(alpha-s.Rational(3,4))==0
assert s.expand(gamma_a-s.Rational(3,4))==0
if vertex=="lambda":
 # Vlambda=gradient of ∫φ|∇φ|², so homogeneous score gradient d=Vlambda itself.
 for n,dn in enumerate([d0,d1,d2]):
  assert vec(coeff(beta(phi),n))==dn
 assert val.coeff(z,2)==0
print("adjoint all odd cos legs and gradient control PASS")
