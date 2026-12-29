from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from itertools import product,permutations
from functools import lru_cache
from math import isqrt
import contextlib,io,json,hashlib,sys
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_passive_gram_all/bochner.py'
env={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('N=len(pairs);ia=')[0],env)
W=env['W'];WS=env['WS'];PL=env['PL'];PU=env['PU'];quartic=env['quartic'];canonical=env['canonical'];add=env['add'];neg=env['neg'];sub=env['sub'];s=env['s'];a0=env['a']
K=lambda p:9*sum(x*x for x in p);a=lambda p:K(p)+F(5,2)
Z=(0,0,0)
aa,bb=((1,1,0),(1,1,0)) if "--bb" in sys.argv else ((1,0,0),(1,2,0));cc=(2,2,0)
C=defaultdict(F)
for i in (aa,bb): C[neg(cc),i]+=1;C[i,neg(cc)]-=1
if "--joint" in sys.argv:
 C=defaultdict(F);ratio=F(sys.argv[-1]);
 for i,v in [((1,1,0),F(2)),((1,0,0),-ratio),((1,2,0),-ratio)]: C[neg(cc),i]+=v;C[i,neg(cc)]-=v
if "--raw" not in sys.argv:
 ca=defaultdict(F)
 for ix,sg in product(permutations(range(3)),product((-1,1),repeat=3)):
  def rot(k):return tuple(sg[j]*k[ix[j]] for j in range(3))
  for (k,l),v in C.items():ca[rot(k),rot(l)]+=v/48
 C={kl:v for kl,v in ca.items() if v}
M={};DV={}
for k,l in product(W,repeat=2):
 j=neg(add(k,l));v=F(2*(K(l)-K(k)))
 if j in WS and v:
  DV[k,l]=v;M[k,l]=v/(a(k)+a(l)+a(j))
P={kl:v/(a(kl[0])+a(kl[1])+a(neg(add(*kl)))) for kl,v in C.items()}
for arr in [C,M,P]:
 for k,l in product(W,repeat=2):
  j=neg(add(k,l))
  if j in WS: assert arr.get((k,l),0)+arr.get((l,j),0)+arr.get((j,k),0)==0
# polynomial dictionary: tuple of roots to exact coeff, stationary charge 0.
def poly():return defaultdict(F)
def addp(p,q,c=F(1)):
 for r,v in q.items():p[r]+=c*v
def inner(A,B):
 out=poly()
 for (k,l),v in B.items():
  out[tuple(sorted((add(k,l),neg(add(k,l)))))] += A.get((k,l),0)*v/2
 return out
def energy(A,B,gaussian=False):
 out=poly()
 for (k,l),v in B.items():
  u=A.get((k,l),0)
  out[()]+=u*v/2
  out[tuple(sorted((add(k,l),neg(add(k,l)))))] += (a(k) if gaussian else a0[k])*u*v
 if gaussian:return out
 # Hess quartic: same first-slot contraction as prior verified HH.
 # for each B_{k',l}, A_{k,l}; y=−k'−l,x=k+l, φ²_{−x−y}
 for (k2,l),v in B.items():
  y=neg(add(k2,l))
  for k in W:
   u=A.get((k,l),0)
   if not u:continue
   x=add(k,l);q=neg(add(x,y))
   for p in W:
    z=sub(q,p)
    if z in WS:out[tuple(sorted((x,y,p,z)))]+=u*v/2
 return out
def delta_gamma(A):
 out=defaultdict(poly)
 # δγ output p, sum a(k) A_{k,-p} :X_k X_l:
 for (k,l),v in A.items():
  p=neg(l);j=sub(p,k)
  out[p][tuple(sorted((k,j)))]+=a(k)*v
  if j==neg(k):out[p][()]-=a(k)*v*s(k)
 return out
def normvec(A):
 out=poly()
 for p,pp in A.items():
  for r1,v in pp.items():
   for r2,u in pp.items():out[tuple(sorted(tuple(neg(k) for k in r1)+r2))]+=u*v
 return out
def gamma_expect(r):
 if not r:return F(1)
 if len(r)==2:return s(r[0]) if r[0]==neg(r[1]) else F(0)
 k,l,j,p=r
 return sum(s(k)*s(u) for y,u,v in [(l,j,p),(j,l,p),(p,l,j)] if k==neg(y) and u==neg(v))
def gy(p):return sum(v*gamma_expect(r) for r,v in p.items())
rots=list(product(permutations(range(3)),product((-1,1),repeat=3)))
@lru_cache(None)
def orbit(r):
 if not r:return r
 return min(tuple(sorted(tuple(sg[j]*k[ix[j]] for j in range(3)) for k in r)) for ix,sg in rots)
def group(p):
 out=poly()
 for r,v in p.items():out[orbit(r)]+=v
 return out
def iv(p):
 lo=hi=F(0);parts={}
 for r,v in group(p).items():
  if not v:continue
  if not r:l=h=F(1)
  elif len(r)==2:
   assert r[0]==neg(r[1]);l,h=PL[r[0]],PU[r[0]]
  else:
   assert len(r)==4 and all(sum(k[i] for k in r)==0 for i in range(3));l,h=quartic(canonical(r))
  if v<0:l,h=h,l
  lo+=v*l;hi+=v*h
  pp=parts.setdefault(len(r),[F(0),F(0),0]);pp[0]+=v*l;pp[1]+=v*h;pp[2]+=1
 return lo,hi,parts
# exact Gaussian cross checks
assert gy(energy(M,P,True))==gy(inner(DV,P))==gy(inner(M,C))
assert gy(normvec(delta_gamma(P)))==gy(inner(C,P))==gy(energy(P,P,True))
# S corrected and residual P
cross=poly();addp(cross,inner(DV,P));addp(cross,inner(M,C));addp(cross,energy(M,P),-1)
err2=poly();addp(err2,normvec(delta_gamma(P)));addp(err2,energy(P,P));addp(err2,inner(C,P),-2)
def sqrtup(x,n=10**10):return F(isqrt(x.numerator*n*n//x.denominator)+1,n)
lo,hi,parts=iv(cross);el,eh,ep=iv(err2);e=sqrtup(max(eh,F(0)));E=F('23.603')*e
print(json.dumps({'gaussian_cross':float(gy(inner(M,C))),'cross_interval':[float(lo),float(hi)],'cross_parts':{k:[float(x)for x in v]for k,v in parts.items()},'P_resid2_interval':[float(el),float(eh)],'P_resid_parts':{k:[float(x)for x in v]for k,v in ep.items()},'P_resid_bound':float(e),'M_resid_bound':23.603,'error':float(E),'final_interval':[float(lo-E),float(hi+E)],'exact_gamma_checks':True},indent=2))
def crossvec(A,B):
 out=poly()
 for p,pp in A.items():
  if p not in B:continue
  for r1,v in pp.items():
   for r2,u in B[p].items():out[tuple(sorted(tuple(neg(k) for k in r1)+r2))]+=u*v
 return out
Rcross=crossvec(delta_gamma(M),delta_gamma(P));addp(Rcross,energy(M,P));addp(Rcross,inner(DV,P),-1);addp(Rcross,inner(M,C),-1)
rl,rh,rp=iv(Rcross)
print(json.dumps({'Rcross_interval':[float(rl),float(rh)],'Rcross_parts':{k:[float(x)for x in v]for k,v in rp.items()},'half_projector_error_interval':[float((rl-E)/2),float((rh+E)/2)],'final_half_interval':[float(lo+(rl-E)/2),float(hi+(rh+E)/2)]},indent=2))
# Directed decimal guards (no float dependence in scientific sign).
def floor(x,D=10**12):return F(x.numerator*D//x.denominator,D)
def ceil(x,D=10**12):return -floor(-x,D)
def directed(l,h):return [str(floor(l)),str(ceil(h))]
# use sealed controlled FULL residual polynomial cap, with independent prior fallback


fallback=F('26.930623')*e
if "--raw" not in sys.argv:
 pass
print(json.dumps({'directed_cross_interval':directed(lo,hi),'directed_P_resid2_upper':str(ceil(eh)),'P_resid_exact_sqrt_upper':str(e),'directed_Rcross_interval':directed(rl,rh),'directed_final_ordinary_interval':directed(lo-E,hi+E),'directed_final_half_interval':directed(lo+(rl-E)/2,hi+(rh+E)/2),'directed_fallback_half_interval':directed(lo+(rl-fallback)/2,hi+(rh+fallback)/2),'C_support':len(C),'P_support':len(P),'C_real_after_projection':all(C.get((neg(k),neg(l)),0)==v for (k,l),v in C.items()),'sign_guard_PASS':bool(hi+E<0),'dependency_SHA256':{str(z.relative_to(root)):hashlib.sha256(z.read_bytes()).hexdigest() for z in [src,root/'fn_history_R3_hodge_score_control/REPORT_ZH.md',root/'tirg_actual_passive_charge_schur_moments/refine.py']}},indent=2))
