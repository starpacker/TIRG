import sympy as s
from itertools import product
from collections import defaultdict
R=3
Ret={p for p in product(range(-R,R+1),repeat=2) if sum(t*t for t in p)<=R*R}
vis={(0,1),(1,1),(1,2)}
hb=sorted(p for p in Ret if (p==(0,0) or p>tuple(-x for x in p)) and p not in vis)
def cos(p):return {p:s.Rational(1,2),tuple(-t for t in p):s.Rational(1,2)} if p!=(0,0) else {p:s.S.One}
def mul(a,b):
 d=defaultdict(lambda:s.S.Zero)
 for p,v in a.items():
  for q,w in b.items():d[tuple(x+y for x,y in zip(p,q))]+=v*w
 return dict(d)
def vec(a):return s.Matrix([a.get(p,0)*(1 if p==(0,0) else 2) for p in hb])
def sc(a,c):return {p:c*v for p,v in a.items()}
c=cos((1,2)); b=cos((1,1)); e=cos((0,1)); H=s.Matrix.hstack(*(vec(sc(mul(mul(c,c),cos(p)),3)) for p in hb))
assert vec(sc(mul(mul(c,c),b),3))==s.zeros(len(hb),1)
assert vec(sc(mul(mul(c,c),e),3))==s.zeros(len(hb),1)
ybe=-H.inv()*vec(sc(mul(c,mul(b,e)),6))
assert H*ybe+vec(sc(mul(c,mul(b,e)),6))==s.zeros(len(hb),1)
assert ybe[hb.index((0,0))]==-1
print('nonzero hidden mixed graph',[(hb[i],v) for i,v in enumerate(ybe) if v])
for name,d0,db in [('J',-s.Rational(135,4),-s.Rational(306,5)),('beta',s.Rational(45,4),s.Rational(126,5)),('lambda',s.Rational(45,2),s.Rational(36))]:
 C=db/2+d0*ybe[hb.index((0,0))]
 print(name,'unnorm mixed S',C,'normalized',2*s.sqrt(2)*C)
