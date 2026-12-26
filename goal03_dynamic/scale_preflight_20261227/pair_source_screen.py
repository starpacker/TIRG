"""Exact real stationary zero-lag pair-current polynomial with one OU Poisson control.
The enclosure uses old certified centered density radius. No finite-lag or KL claim."""
import sys,json
from fractions import Fraction as F
from collections import Counter
from itertools import permutations,product
from math import factorial as fac,prod,isqrt
from pathlib import Path
root=Path('/tmp/tirg-active/goal03_dynamic')
sys.path.insert(0,str(root/'density_lag_variance'))
import solve as z
m=z.m;scalar=z.scalar
modes=z.modes;ids=z.ids;acts=z.acts
gc={}
for w,test,u in json.load(open(root/'density_adjoint4/g.json')):
 gc[bytes.fromhex(w)]=F(round(u*10**12),10**12)
rho=F(json.load(open(root/'density_hist_radius/357.json'))['error'])
def rt(x):
 n=isqrt(x.numerator*10**80//x.denominator);return F(n+int(n*n*x.denominator<x.numerator*10**80),10**40)
def db(a):
 # D·∇|Y_a|², including conjugate
 out=scalar.move(m.defect(a,1),m.neg(a));out.update(scalar.move(m.defect(m.neg(a),1),a));return out
def prod_center(a,B):
 out=scalar.move(scalar.move(B,a),m.neg(a))
 for w,v in B.items():out[w]-=v/m.q[a]
 return out
def source(a,b):
 DA=prod_center(b,db(a)); DB=prod_center(a,db(b));P=Counter()
 for w,v in DB.items():P[w]+=2*m.q[a]*v/(m.q[a]+m.q[b])
 for w,v in DA.items():P[w]-=2*m.q[b]*v/(m.q[a]+m.q[b])
 return P
def price(P):
 d=Counter();count={}
 for word,v in P.items():
  if not v:continue
  x=bytes(ids[k]for k in word)
  orb={bytes(sorted(x.translate(op)))for op in acts};r=min(orb);d[r]+=v;count[r]=len(orb)
 gauss=d[b''];cen=gauss
 var=F()
 for w,v in d.items():
  if not w:continue
  q0=prod(m.q[modes[i]] for i in w)
  var+=v*v*prod(fac(n)for n in Counter(w).values())/(count[w]*q0)
  cen+=v*gc.get(w,F(0))/q0
 sd=rt(var)
 return dict(terms=len(d),center=float(cen),gaussian=float(gauss),sd=float(sd),interval=[float(cen-rho*sd),float(cen+rho*sd)],abs_radius=float(rho*sd))
a=(1,0,0);b=(1,1,0);c=(1,2,0)
out={'scope':'exact rational zero-lag source polynomial and stationary radius; decimals diagnostic; no finite-lag claim',
'pairs':[{ 'pair':[a,b], **price(source(a,b))},{'pair':[b,c],**price(source(b,c))},{'pair':[a,c],**price(source(a,c))}]}
print(json.dumps(out,indent=2));Path('pair_source_screen.json').write_text(json.dumps(out,indent=2)+'\n')
