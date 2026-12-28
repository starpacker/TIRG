"""Exact local projected next-tail A graph coefficient R3/4/5/6.
Assumes stronger log-tail Lipschitz lemma (proved separately).
No physical data; unit g=u=1 scales result g²/u.
"""
from pathlib import Path
from itertools import product,combinations_with_replacement
from collections import defaultdict
from functools import lru_cache
import sympy as s,json,sys,time
P=Path(__file__).parent
neg=lambda x:tuple(-a for a in x);add=lambda p,q:tuple(x+y for x,y in zip(p,q));dot=lambda p,q:9*sum(x*y for x,y in zip(p,q));can=lambda p:min(p,neg(p));z=(0,0,0)
a,b,c=map(can,((1,0,0),(1,1,0),(1,2,0)));e=c;alpha=s.Rational(1,4)
@lru_cache(None)
def ef(p):return {z:s.S(1)}if p==z else {p:1/s.sqrt(2),neg(p):1/s.sqrt(2)}
@lru_cache(None)
def I(*args):
 d={z:s.S(1)}
 for p in args:
  new=defaultdict(lambda:s.S(0))
  for q,u in d.items():
   for l,v in ef(p).items():new[add(q,l)]+=u*v
  d=new
 return s.simplify(d.get(z,s.S(0)))
@lru_cache(None)
def G3(i,j,k,l):return I(i,j,k,l)
@lru_cache(None)
def G2(i,j,k):return I(i,e,j,k)
@lru_cache(None)
def H(i,j):return I(i,e,e,j)/2
@lru_cache(None)
def D2B(i,j,k):
 d=s.S(0)
 for p,u in ef(j).items():
  for q,v in ef(k).items():d+=(-2*dot(p,q))*u*v*ef(i).get(neg(add(p,q)),0)
 return s.simplify(d)
@lru_cache(None)
def DB(i,j):return D2B(i,e,j)
def B(i):return D2B(i,e,e)/2
def simp(M):return M.applyfunc(s.simplify)
def symblocks(W):
 todo=set(W);out=[]
 while todo:
  d={min(todo)}
  while True:
   n=d|{k for k in todo if any(H(k,j)!=0 for j in d)}
   if n==d:break
   d=n
  out.append(sorted(d));todo-=d
 return out
def run(R):
 W=sorted({can((i,j,0))for i in range(-R,R+1) for j in range(-R,R+1)if i*i+j*j<=R*R})
 O=[p for p in W if p[0]%2==0];E=[p for p in W if p[0]%2!=0];hE=[p for p in E if p not in (a,b,c)]
 assert all(I(k,e,e,e)/6==(alpha if k==e else 0)for k in W)
 HO=s.Matrix([[H(i,j)for j in O]for i in O]);HE=s.Matrix([[H(i,j)for j in E]for i in E]);oi={k:i for i,k in enumerate(O)};ei={k:i for i,k in enumerate(E)}
 OB=symblocks(O);EB=symblocks(E);hblocks=symblocks(hE);Bb=next(bb for bb in EB if b in bb)
 hmat=lambda bb:s.Matrix([[H(i,j)for j in bb]for i in bb])
 # Sparse block inverse, exact
 def block_solve(bb_all,source,shift=0):
  out={}
  for bb in bb_all:
   S=s.Matrix([source.get(k,s.S(0))for k in bb])
   if not any(S):out.update({k:s.S(0)for k in bb});continue
   x=simp((hmat(bb)+shift*s.eye(len(bb))).inv()*S);out.update(dict(zip(bb,x)))
  return out
 Bd={i:B(i)for i in O}
 d0=block_solve(OB,{i:s.simplify(sum(H(i,k)*v for k,v in Bd.items()if v and H(i,k)!=0)+alpha*DB(e,i))for i in O},2*alpha)
 wd={i:s.simplify(Bd[i]-d0[i])for i in O}
 # Hess odd-even via small invariant blocks
 Cdict={}
 for U in OB:
  for V in EB:
   RHS=s.Matrix([[s.simplify(alpha*D2B(e,i,j)+sum(DB(k,i)*H(k,j)for k in V)+sum(DB(k,j)*H(k,i)for k in U)+sum(v*G2(k,i,j)for k,v in wd.items()if v))for j in V]for i in U])
   if not any(RHS):continue
   Cvar=s.Matrix(len(U),len(V),lambda i,j:s.Symbol(f'C{i}_{j}'))
   sol=s.solve(list(hmat(U)*Cvar+Cvar*hmat(V)+alpha*Cvar-RHS),list(Cvar),dict=True)[0]
   C=simp(Cvar.subs(sol));assert simp(hmat(U)*C+C*hmat(V)+alpha*C-RHS)==s.zeros(len(U),len(V))
   for i,k in enumerate(U):
    for j,l in enumerate(V):
     if C[i,j]:Cdict[k,l]=C[i,j]
 C=lambda i,j:Cdict.get((i,j),s.S(0))
 # χ2 gradient from transport derivative, actual RHS=2 C^T d-DB^T d-C^T B.
 e2=block_solve(EB,{j:s.simplify(sum((2*d0[i]-Bd[i])*C(i,j)-DB(i,j)*d0[i]for i in O))for j in E},alpha)
 # J_b tangent hidden and x2 second derivative
 jb={b:s.S(1)}
 jb.update(block_solve(hblocks,{i:-H(i,b)for i in hE}));jb={k:v for k,v in jb.items()if v}
 assert set(jb)<=set(Bb)
 x2=block_solve(hblocks,{i:-s.simplify(sum(v*w*G2(i,j,k)for j,v in jb.items()for k,w in jb.items()))for i in hE});x2={k:v for k,v in x2.items()if v}
 # third tensor T_{i,j,k} j,k∈Bb, solve for each odd block U.
 Tdict={}
 for U in OB:
  jk=list(combinations_with_replacement(Bb,2));keys=list(product(U,jk));keys=[(i,j,k)for i,(j,k) in keys]
  rhs=[]
  for i,j,k in keys:
   rr=sum(v*G3(l,i,j,k)for l,v in wd.items()if v)
   rr+=sum(DB(l,i)*G2(l,j,k)for l in E)
   rr+=sum(DB(l,j)*G2(l,i,k)+DB(l,k)*G2(l,i,j)for l in O)
   rr+=sum(D2B(l,i,j)*H(l,k)+D2B(l,i,k)*H(l,j)for l in Bb)
   rr+=sum(D2B(l,j,k)*H(l,i)for l in U)
   rr-=sum(C(l,j)*G2(l,i,k)+C(l,k)*G2(l,i,j)for l in O)
   rr-=sum(C(i,l)*G2(l,j,k)for l in E)
   rhs.append(s.simplify(rr))
  if not any(rhs):continue
  # sparse assembly H on each index, symmetric jk
  ix={t:n for n,t in enumerate(keys)};M=s.zeros(len(keys))
  for n,(i,j,k)in enumerate(keys):
   for l in U:M[n,ix[l,j,k]]+=H(i,l)
   for l in Bb:
    M[n,ix[(i,*sorted((l,k)))]]+=H(j,l)
    M[n,ix[(i,*sorted((j,l)))]]+=H(k,l)
  v=simp(M.inv()*s.Matrix(rhs));assert simp(M*v-s.Matrix(rhs))==s.zeros(len(keys),1)
  for key,val in zip(keys,v):
   if val:Tdict[key]=val
 tbb={i:s.simplify(sum(v*w*Tdict.get((i,*sorted((j,k))),s.S(0))for j,v in jb.items()for k,w in jb.items()))for i in O}
 # d(s)=d0+s d1+s² d2
 d1={i:s.simplify(sum(C(i,j)*v for j,v in jb.items()))for i in O}
 d2={i:s.simplify((tbb[i]+sum(C(i,j)*v for j,v in x2.items()))/2)for i in O}
 H1=s.Matrix([[s.simplify(sum(v*G2(i,j,k)for k,v in jb.items()))for j in O]for i in O])
 H2=s.Matrix([[s.simplify((sum(v*w*G3(i,j,k,l)for k,v in jb.items()for l,w in jb.items())+sum(v*G2(i,j,k)for k,v in x2.items()))/2)for j in O]for i in O])
 vec=lambda d:s.Matrix([d[i]for i in O])
 z0=simp(HO.inv()*vec(d0));z1=simp(HO.inv()*(vec(d1)-H1*z0));z2=simp(HO.inv()*(vec(d2)-H1*z1-H2*z0))
 B0=s.Matrix([[DB(c,i)for i in O]])
 B1=s.Matrix([[s.simplify(sum(v*D2B(c,k,i)for k,v in jb.items()))for i in O]])
 B2=s.Matrix([[s.simplify(sum(v*D2B(c,k,i)for k,v in x2.items())/2)for i in O]])
 T0=s.Matrix([[G2(i,j,c)for j in O]for i in O])
 T1=s.Matrix([[s.simplify(sum(v*G3(i,j,k,c)for k,v in jb.items()))for j in O]for i in O])
 # J_c(s)=c−s² x2/2. In D H(x*(s))[J_c], s² cancels exactly.
 Hcorr=-s.Rational(1,2)*sum(v*(e2[k]+sum(C(i,k)*z0[oi[i]]for i in O))for k,v in x2.items())
 beta0=s.simplify((B0*z0)[0]-(z0.T*T0*z0)[0]/2)
 beta1=s.simplify((B0*z1+B1*z0)[0]-(z0.T*T0*z1)[0]-(z0.T*T1*z0)[0]/2)
 beta2=s.simplify((B0*z2+B1*z1+B2*z0)[0]-(z0.T*T0*z2)[0]-(z1.T*T0*z1)[0]/2-(z0.T*T1*z1)[0]+Hcorr)
 assert beta1==0
 data=lambda d:[(k,str(v))for k,v in d.items()if v]
 out=dict(R=R,O=O,E=E,Bblock=Bb,Jb=data(jb),x2=data(x2),d=data(d0),chi2_grad=data(e2),d1=data(d1),tbb=data(tbb),d2=data(d2),z0=data(dict(zip(O,z0))),z1=data(dict(zip(O,z1))),z2=data(dict(zip(O,z2))),hidden_correction=str(s.simplify(Hcorr)),beta0=str(beta0),beta1=str(beta1),beta2=str(beta2),beta2_value=float(beta2),nonzero=bool(beta2!=0))
 print(out,flush=True);return out
if __name__=='__main__':
 Rs=list(map(int,sys.argv[1:]))or [3,4,5,6];rows=[]
 for R in Rs:
  rows.append(run(R));(P/('A_GENERAL_GRAPH_'+('_'.join(map(str,Rs)))+'.json')).write_text(json.dumps(rows,indent=2)+'\n')
