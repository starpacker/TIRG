"""Exact rational F=H+K+T3 and radial action moment bins, original fixed box."""
from pathlib import Path
import sys,json,time
from fractions import Fraction as F
from math import comb,factorial as fac,ceil
from collections import Counter
from functools import cache
from itertools import combinations
here=Path(__file__).resolve().parent
ROOT=Path('/tmp/tirg-active/goal03_dynamic')
sys.path[:0]=[str(ROOT/'density_hodge_second'), str(here.parent/'visible_stein_third')]
from conditional_lift import fh,hd,S,O,multi,wc,total,canonical
import four,mass
from forms import fmt,ur
U=10**45
A={tuple(tuple(x)for x in r['W']):{tuple(x):F(a)for x,a,e in r['A']}for r in json.load(open('/tmp/tirg-certificate-20261226/third_hodge_rank4.json'))['table']}
@cache
def coeff(W):
 p,V,l=fh.slots(W)
 return V,A[W],l
@cache
def Fc(u,v,R):
 if u==v:return F()
 W=tuple(sorted((u,v)+R));d=len(W)-1
 if d<=0 or d>4:return F()
 Wc=canonical(W)
 # explicit cube orbit mapping: determine canonical transform and both lower slots.
 b=bytes(fh.index[x]for x in W)
 for perm in fh.group:
  M=bytes(sorted(perm[x]for x in b))
  if M==bytes(fh.index[x]for x in Wc):
   a=fh.vectors[perm[fh.index[u]]];c=fh.vectors[perm[fh.index[v]]]
   break
 else:raise RuntimeError
 V,A3,l=coeff(Wc)
 z=d*(V[a]-V[c]+A3[a]-A3[c])/l
 if len(W)==3:z+=hd.h(c,fh.neg(a))
 return z
# Faster canonical marked access in orbit loops
def Ccanon(W,u,v):
 if u==v:return F()
 V,A3,l=coeff(W);d=len(W)-1
 return d*(V[u]-V[v]+A3[u]-A3[v])/l+(hd.h(v,fh.neg(u))if len(W)==3 else F())
def moments(B,E,scope):
 H=[[{p:F(z,U*mass.orbits(p)*comb(d,l))for p,z in row.items()}for l,row in enumerate(level)]for d,level in enumerate(B)]
 N={p:mass.orbits(p)for level in H for row in level for p in row}
 for d in range(len(B)):
  for row in H[d]:
   z=sum(v*N[p]for p,v in row.items())*fac(d)
   assert E[d]<=z<=E[d]+F(1,10**34)
 q4=four.fourth(H,N);g2=sum(E.values());g4=sum(q4)
 q8=four.transfer(H,four.transfer(H,[ur(x)for x in q4]));g8=sum(t*t for t in q8)
 sig=F('.4251917227372341')
 mu2=g2+sig*ur(sum(q4[1:]))
 mu4=g4+sig*ur(g8-g4*g4)if g4*g4*(1+sig*sig)<=g8 else ur((1+sig*sig)*g8)
 return dict(scope=scope,gamma2=fmt(g2),gamma4=fmt(g4),gamma8=fmt(g8),true_L2=fmt(ur(mu2)),true_L4=fmt(ur(ur(mu4))),rank=[fmt(E[d])for d in range(len(B))])
def add(B,E,d,R,z,size):
 m=z*z*wc(R)*size;E[d]+=m
 b=ceil(U*m/fac(d))
 for j in range(d+1):
  for A in combinations(R,j):B[d][j][mass.label(total(A))]+=b
def main():
 B=[[Counter()for _ in range(d+1)]for d in range(4)]
 E=Counter();D=[[Counter()for _ in range(d+1)]for d in range(3)];DE=Counter()
 X=[[Counter()for _ in range(d+1)]for d in range(5)];XE=Counter()
 t=time.time()
 for W,size in fh.reps():
  n=len(W);d=n-2
  if d<0:continue
  for u in set(W):
   H=list(W);H.remove(u);H=tuple(H)
   for v in set(H):
    z=Ccanon(W,u,v)
    if not z:continue
    R=list(H);R.remove(v);R=tuple(R)
    add(B,E,d,R,z*fac(d)/multi(R),size)
    if d:
     for w in set(R):
      T=list(R);T.remove(w);T=tuple(T)
      add(D,DE,d-1,T,d*z*fac(d-1)/multi(T),size)
 print('form and derivative assembled',time.time()-t,flush=True)
 for W,size in fh.reps():
  d=len(W)-1
  for u in set(W):
   H=list(W);H.remove(u);H=tuple(H)
   c=F()
   if d:
    for v in set(H):
     R=list(H);R.remove(v);R=tuple(R)
     c+=Ccanon(W,u,v)*F(H.count(v),d)
   if d<=3:c+=F('.824')*Fc(u,O,H)
   if d<=2:
    for v in fh.vectors:c+=F(d+1)*Fc(u,v,tuple(sorted(H+(fh.neg(v),))))/hd.q[v]
   add(X,XE,d,H,c*fac(d)/multi(H),size)
 print('radial action assembled',time.time()-t,flush=True)
 out={'form':moments(B,E,'H+K+T3 Frobenius'), 'derivative':moments(D,DE,'full physical Jacobian tensor of H+K+T3'), 'action':moments(X,XE,'signed F X radial action')}
 print(json.dumps(out,indent=2),flush=True)
 (here/'form_moments.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
