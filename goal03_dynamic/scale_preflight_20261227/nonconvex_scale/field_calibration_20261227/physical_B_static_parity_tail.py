"""Exact cosine-block tail transport Hessian/curl for B camera.
Gaussian-free finite Galerkin quartic homogeneous transport at pure high-c ray.
No physical sampling.
"""
from pathlib import Path
from itertools import product
from collections import defaultdict
from functools import lru_cache
import sympy as s,json
P=Path(__file__).parent
neg=lambda x:tuple(-a for a in x)
add=lambda p,q:tuple(x+y for x,y in zip(p,q))
dot=lambda p,q:9*sum(x*y for x,y in zip(p,q))
can=lambda p:min(p,neg(p))
z=(0,0,0);a=can((1,0,0));b=can((1,1,0));c=can((2,1,0))
@lru_cache(None)
def ef(p):return {z:s.S(1)} if p==z else {p:1/s.sqrt(2),neg(p):1/s.sqrt(2)}
def mul(f,g,gradient=False):
 d=defaultdict(lambda:s.S(0))
 for p,x in f.items():
  for q,y in g.items():d[add(p,q)]+=x*y*(-dot(p,q) if gradient else 1)
 return dict(d)
def integ(*args):
 v={z:s.S(1)}
 for f in args:v=mul(v,f)
 return s.simplify(v.get(z,s.S(0)))
e=ef(c);e2=mul(e,e);Bpoly=mul(e,e,True);alpha=s.Rational(1,4)
@lru_cache(None)
def H(i,j):return integ(ef(i),e2,ef(j))/2
@lru_cache(None)
def Db(i,j):return 2*integ(ef(i),mul(e,ef(j),True))
@lru_cache(None)
def B(i):return integ(ef(i),Bpoly)
def solve(R):
 W=sorted({can(p)for p in product(range(-R,R+1),repeat=3)if sum(x*x for x in p)<=R*R})
 assert can(tuple(3*x for x in c))not in W
 # Verify G(e)=alpha e: quartic pure c ray
 assert all(integ(ef(p),e,e,e)/6==(alpha if p==c else 0)for p in W)
 def block(init):
  d={init};active=True
  while active:
   n={k for k in W if any(H(k,j)!=0 for j in d)}|d;active=n!=d;d=n
  return sorted(d)
 A,Bb,Z=block(a),block(b),block(z)
 assert not set(A)&set(Bb) and not set(A)&set((b,c)) and not set(Bb)&set((a,c))
 Hmat=lambda block:s.Matrix([[H(i,j)for j in block]for i in block])
 HA,HB,HZ=map(Hmat,(A,Bb,Z))
 # gradient supported by zero/2c block; all source terms off block zero.
 BV=s.Matrix([B(p)for p in Z]);dbte=s.Matrix([Db(c,p)for p in Z])
 assert all(B(p)==0 and Db(c,p)==0 for p in W if p not in Z)
 d=(HZ+2*alpha*s.eye(len(Z))).inv()*(HZ*BV+alpha*dbte);d=d.applyfunc(s.simplify)
 W0={p:s.simplify(v)for p,v in zip(Z,BV-d)}
 # cross Hessian source AB. Need DB(v)·H(w), both Hv and Hw supported in A/B.
 RHS=s.Matrix([[s.simplify(alpha*2*integ(e,mul(ef(i),ef(j),True))+
  sum(Db(k,i)*H(k,j)for k in Bb)+sum(Db(k,j)*H(k,i)for k in A)+
  sum(v*integ(ef(k),e,ef(i),ef(j))for k,v in W0.items())) for j in Bb]for i in A])
 CC=s.Matrix(len(A),len(Bb),lambda i,j:s.Symbol(f'C{i}_{j}'))
 sol=s.solve(list(HA*CC+CC*HB+alpha*CC-RHS),list(CC),dict=True)[0];C=CC.subs(sol).applyfunc(s.simplify)
 assert (HA*C+C*HB+alpha*C-RHS).applyfunc(s.simplify)==s.zeros(len(A),len(Bb))
 def tangent(block,mat,p):
  k=block.index(p);hidden=[i for i in range(len(block))if i!=k];J=s.zeros(len(block),1);J[k]=1
  if hidden:
   zz= -mat.extract(hidden,hidden).inv()*mat.extract(hidden,[k])
   for i,v in zip(hidden,zz):J[i]=s.simplify(v)
   assert all(s.simplify((mat*J)[i])==0 for i in hidden)
  return J
 Ja,Jb=tangent(A,HA,a),tangent(Bb,HB,b)
 da=s.Matrix([[Db(b,k)for k in A]]);db=s.Matrix([[Db(a,k)for k in Bb]])
 # derivative projected tail b component in a direction, minus reversed
 curl=s.simplify((da*Ja)[0]-(db*Jb)[0]-(C[:,Bb.index(b)].T*Ja)[0]+(C[A.index(a),:]*Jb)[0])
 z0=(HZ.inv()*d).applyfunc(s.simplify)
 mix=s.simplify((Ja.T*C*Jb)[0]-sum(z0[kk]*Ja[ii]*Jb[jj]*integ(ef(k),e,ef(i),ef(j)) for kk,k in enumerate(Z)for ii,i in enumerate(A)for jj,j in enumerate(Bb)))
 out=dict(effective_marginal_chi3_cross_hessian=str(mix),effective_marginal_chi3_cross_numeric=float(mix),R=R,Ablock=A,Bblock=Bb,Zblock=Z,grad_chi=[str(x)for x in d],Ja=[str(x)for x in Ja],Jb=[str(x)for x in Jb],Sylvester= [[str(C[i,j])for j in range(C.cols)]for i in range(C.rows)],projected_curl_unit_g=str(curl),projected_curl_value=float(curl),exact_nonzero=bool(curl!=0),physical_curl_unit_g=str(s.simplify(Db(b,a)-Db(a,b))))
 print(out,flush=True);return out
rows=[solve(R)for R in (3,4,5,6)]
(P/'PHYSICAL_B_STATIC_PARITY_TAIL.json').write_text(json.dumps(dict(scope='actual quartic transport e_c ray, unit g,u choice; effective marginal χ3 cross Hessian + projected curl; no physical trajectory or finite lag',rows=rows),indent=2)+'\n')
