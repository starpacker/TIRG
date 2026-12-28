"""Exact finite Galerkin cosine-block transport: physical λ/J quadratic sources.
No simulations. Based on physical_B_static_parity_tail.py mathematical block construction."""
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
def lin(*terms):
 d=defaultdict(lambda:s.S(0))
 for coef,p in terms:
  for k,v in p.items():d[k]+=coef*v
 return dict(d)
def lap(p):return {k:-dot(k,k)*v for k,v in p.items()}
def integ(*args):
 v={z:s.S(1)}
 for f in args:v=mul(v,f)
 return s.simplify(v.get(z,s.S(0)))
def bilinear(f,g,source):
 grad=mul(f,g,True);mixed=lin((1,mul(f,lap(g))),(1,mul(g,lap(f))))
 if source=='lambda':return lin((-1,grad),(-1,mixed))
 if source=='J':return mixed
 if source=='bare_g':return grad
 raise ValueError(source)
alpha=s.Rational(1,4)
def solve(R,ray,other1,other2,source):
 W=sorted({can(p)for p in product(range(-R,R+1),repeat=3)if sum(x*x for x in p)<=R*R})
 e=ef(ray);e2=mul(e,e);Bpoly=bilinear(e,e,source)
 assert can(tuple(3*x for x in ray))not in W
 @lru_cache(None)
 def H(i,j):return integ(ef(i),e2,ef(j))/2
 @lru_cache(None)
 def Db(i,j):return 2*integ(ef(i),bilinear(e,ef(j),source))
 @lru_cache(None)
 def B(i):return integ(ef(i),Bpoly)
 assert all(integ(ef(p),e,e,e)/6==(alpha if p==ray else 0)for p in W)
 def block(init):
  d={init}
  while True:
   n={k for k in W if any(H(k,j)!=0 for j in d)}|d
   if n==d:return sorted(d)
   d=n
 A,Bb,Z=block(other1),block(other2),block(z)
 assert not set(A)&set(Bb) and not set(A)&set((other2,ray)) and not set(Bb)&set((other1,ray))
 Hmat=lambda block:s.Matrix([[H(i,j)for j in block]for i in block])
 HA,HB,HZ=map(Hmat,(A,Bb,Z))
 BV=s.Matrix([B(p)for p in Z]);dbte=s.Matrix([Db(ray,p)for p in Z])
 assert all(B(p)==0 and Db(ray,p)==0 for p in W if p not in Z)
 d=(HZ+2*alpha*s.eye(len(Z))).inv()*(HZ*BV+alpha*dbte);d=d.applyfunc(s.simplify)
 W0={p:s.simplify(v)for p,v in zip(Z,BV-d)}
 RHS=s.Matrix([[s.simplify(alpha*2*integ(e,bilinear(ef(i),ef(j),source))+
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
 Ja,Jb=tangent(A,HA,other1),tangent(Bb,HB,other2)
 z0=(HZ.inv()*d).applyfunc(s.simplify)
 mix=s.simplify((Ja.T*C*Jb)[0]-sum(z0[kk]*Ja[ii]*Jb[jj]*integ(ef(k),e,ef(i),ef(j)) for kk,k in enumerate(Z)for ii,i in enumerate(A)for jj,j in enumerate(Bb)))
 out=dict(R=R,source=source,ray=ray,other1=other1,other2=other2,mix=str(mix),Ablock=A,Bblock=Bb,Zblock=Z,grad_chi=[str(x)for x in d],Ja=[str(x)for x in Ja],Jb=[str(x)for x in Jb])
 return mix,out
rows=[]; matrices={}
for R in (3,4):
 mat=[]
 for ray,p,q in [(c,a,b),(b,a,c)]:
  vals=[]
  for src in ('lambda','J','bare_g'):
   val,row=solve(R,ray,p,q,src);rows.append(row);vals.append(val)
  assert s.simplify(vals[0]+vals[1]+vals[2])==0
  if ray==c:assert vals[2]==({3:27*s.sqrt(2)/10,4:-2151*s.sqrt(2)/70}[R])
  mat.append(vals[:2])
 M=s.Matrix(mat);det=s.simplify(M.det());print(R,'matrix=',M,'det=',det,flush=True)
 matrices[str(R)]={'matrix':[[str(v)for v in r]for r in mat],'det':str(det)}
(P/'ACTUAL_B_TAIL_LAMBDA_J_MATRIX.json').write_text(json.dumps(dict(scope='actual quartic stationary tail transport; no trajectory',rows=rows,matrices=matrices),indent=2)+'\n')
