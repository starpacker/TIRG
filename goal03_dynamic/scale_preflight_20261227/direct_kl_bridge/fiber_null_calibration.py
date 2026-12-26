"""Exact finite nonlinear Gaussian camera: tangent null regression without conditional likelihood fitting."""
from fractions import Fraction as F
import sympy as s
import json
from pathlib import Path
from itertools import product
from functools import lru_cache
x,y,e=s.symbols('x y e')
v=(x,y,e); sig=s.Rational(1,3)
C=x+(y*y-1)/s.Integer(5)+sig*e
Z=1+(x*x-1)/s.Integer(10)+(y*y-1)/s.Integer(5)
def poly(f):return s.Poly(s.expand(f),*v)
def moment(f):
 return sum(c*prod(s.factorial2(n-1) if n else 1 for n in ns)for ns,c in poly(f).terms() if all(n%2==0 for n in ns))
from math import prod
def null(i,a):
 b=-s.diff(C,v[i])/sig*a
 return s.expand(v[i]*a-s.diff(a,v[i])+e*b-s.diff(b,e))
E=moment(C*C);B= C*C-E
assert moment(Z)==1 and moment(C)==0
out={}
for d in [0,1,2,3,4]:
 bas=[];labels=[]
 for i in (0,1):
  for p in product(range(d+1),repeat=3):
   if sum(p)>d:continue
   a=prod(z**j for z,j in zip(v,p));t=null(i,a)
   assert all(moment(t*C**k)==0 for k in range(4))
   bas.append(t);labels.append((i,p))
 # Use independent basis columns selected by exact coefficient rank (no hidden probabilistic fit).
 allbas=[B]+bas
 keys=sorted({p for t in allbas for p,c in poly(t).terms()})
 mat=s.Matrix([[poly(t).coeff_monomial(k)for t in allbas]for k in keys])
 _,ind=mat.rref();chosen=[allbas[i]for i in ind]
 G=s.Matrix([[moment(a*b)for b in chosen]for a in chosen])
 rhs=s.Matrix([moment(a*(Z-1))for a in chosen])
 w=G.inv()*rhs
 assert ind[0]==0
 c=w[0]
 # positive quadratic f=1+c(C²−E C²)
 assert c>=0 and 1-c*E>0
 f=1+c*B;z=sum(w[i]*a for i,a in enumerate(chosen)if ind[i]!=0)
 mse=moment((Z-f-z)**2)
 mse0=moment((Z-f)**2)
 assert all(moment(z*C**k)==0 for k in range(5))
 out[str(d)]=dict(controls=len(chosen)-1,f_quadratic=str(c),f_min=str(1-c*E),residual_MSE=float(mse),without_null_MSE=float(mse0),certified_chi_square_price=float(mse/(1-c*E)))
 print(d,out[str(d)],flush=True)
(Path(__file__).resolve().parent/'fiber_null_calibration.json').write_text(json.dumps(dict(scope='exact synthetic nonlinear Gaussian camera; all residual moments computed rationally, not physical estimate',by=out),indent=2)+'\n')
