"""True R3 Hodge score gradient residual via weighted 2-form Bochner.
Exact quartic coefficient aggregation and true static intervals, no physical data."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement,permutations,product
from functools import lru_cache
from collections import Counter,defaultdict
from math import factorial,isqrt
import json,contextlib,io,hashlib
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_passive_gram_all/bochner.py'
env={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('N=len(pairs);ia=')[0],env)
W=env['W']; WS=env['WS']; PL=env['PL'];PU=env['PU'];quartic=env['quartic'];canonical=env['canonical']
add=env['add'];neg=env['neg'];sub=env['sub']; s=env['s'];a0=env['a']
K=lambda p:9*sum(x*x for x in p);m=F(5,2);a=lambda k:K(k)+m
@lru_cache(None)
def cc(k,l):
 j=neg(add(k,l))
 if k not in WS or l not in WS or j not in WS:return F(0)
 return F(2*(K(l)-K(k)))/(a(k)+a(l)+a(j))
@lru_cache(None)
def w(k,l):
 p=add(k,l)
 if p not in WS:return F(0)
 return (a(k)*cc(k,neg(p))+a(l)*cc(l,neg(p)))/2
rots=list(product(permutations(range(3)),product((-1,1),repeat=3)))
def rot(p,r):
 ix,sg=r;return tuple(sg[j]*p[ix[j]] for j in range(3))
@lru_cache(None)
def HHraw(x,y):
 return sum(cc(sub(x,l),l)*cc(sub(neg(y),l),l)for l in W)
@lru_cache(None)
def HH(x,y):
 cand=min(tuple(sorted((rot(x,r),rot(y,r)))) for r in rots)
 return HHraw(*cand)
# polynomial constant and degree2 coefficients, collect cancellations BEFORE interval.
con=F(0);lin=defaultdict(F)
# norm of Wγ mean removal at output0:
z0=sum(w(k,neg(k))*s(k) for k in W)
con+=z0*z0
for k in W:lin[k]+=-2*z0*w(k,neg(k))
# ∇M norm, Hess kinetic and -2〈dV,M〉
for k in W:
 for l in W:
  c=cc(k,l)
  if not c:continue
  j=neg(add(k,l))
  con+=c*c/2
  lin[j]+=a0[k]*c*c-2*(K(l)-K(k))*c
# dM=0 by cyclic triangle telescoping; test algebra exact.
for k in W:
 for l in W:
  j=neg(add(k,l))
  if j in WS:assert cc(k,l)+cc(l,j)+cc(j,k)==0
# True Gaussian Wγ norm consistency (Wick2 multilinear output)
g2=F(0)
for p in W:
 terms=defaultdict(F)
 for k in W:
  l=sub(p,k)
  if l in WS: terms[tuple(sorted((k,l)))]+=w(k,l)
 for roots,v in terms.items():
  n=(2 if roots[0]==roots[1] else 1)*s(roots[0])*s(roots[1]);g2+=v*v*n
# Previous exact γ norm upper 52.099335, ensure signs and metric.
assert F(5209933,100000)**2<g2<F(52099336,1000000)**2
# Group cubic orbit squared modes lin; actual true P symmetry, all coefficients.
linlo=linhi=con
for k,v in lin.items():
 if v>=0:linlo+=v*PL[k];linhi+=v*PU[k]
 else:linlo+=v*PU[k];linhi+=v*PL[k]
# enumerate unordered retained quartet roots total0; cubic orbit reps.
allroots=set()
for k,l,j in combinations_with_replacement(W,3):
 p=neg(add(add(k,l),j))
 if p in WS and p>=j:allroots.add((k,l,j,p))
rows=[];pending=set(allroots);numquart=len(allroots);count=0;ql=qu=F(0);qg=F(0);gn=F(0);qparts={'power':[F(0),F(0)],'other':[F(0),F(0)]}
# Gaussian quartic expectation exact.
def gm(roots):
 k,l,j,p=roots;return sum(s(k)*s(y) for y,u,v in [(l,j,p),(j,l,p),(p,l,j)] if k==neg(y) and u==neg(v))
while pending:
 roots=min(pending)
 orbit={tuple(sorted(rot(k,r)for k in roots))for r in rots}
 assert orbit<=allroots
 pending-=orbit;count+=1
 coef=F(0)
 for i,j in combinations(range(4),2):
  u,v=[k for k in range(4)if k not in (i,j)]
  coef+=w(roots[i],roots[j])*w(roots[u],roots[v])+HH(roots[i],roots[j])/2
 mult=F(4,len(orbit)) if False else F(4*len(orbit))
 for n in Counter(roots).values(): mult/=factorial(n)
 coef*=mult
 l,h=quartic(canonical(roots))
 rows.append((roots,coef,l,h,len(orbit)))
 if not coef:continue
 if coef>=0:lo,hi=coef*l,coef*h
 else:lo,hi=coef*h,coef*l
 ql+=lo;qu+=hi;qg+=coef*gm(roots)
 ispower=any(roots[i]==neg(roots[j])for i,j in combinations(range(4),2))
 part=qparts['power' if ispower else 'other'];part[0]+=lo;part[1]+=hi
# γ exact total cancellation check: combined true formula Hess r=1 +quartic evaluated γ
# is NOT zero (μ Hess differs). Instead verify Wγ separate identity in known Gaussian norms.
# Recover known gamma Witzenbock identity:
gH=F(0);gCross=F(0);gGrad=F(0)
for k in W:
 for l in W:
  c=cc(k,l)
  if not c:continue
  j=neg(add(k,l));gGrad+=c*c/2;gH+=a(k)*c*c*s(j)
  gCross+= (K(l)-K(k))*c*s(j)
assert g2==gCross and g2==gGrad+gH
lo=linlo+ql;hi=linhi+qu
def sqrtup(x,n=10**8):return F(isqrt(x.numerator*n*n//x.denominator)+1,n)
out={'scope':'true passive R3 weighted 2form gradient error upper, no physical data','quartets':numquart,'cubic_orbits':count,'gauss_Hodge_identity_exact':True,'gauss_j_L2':float(sqrtup(g2)),'constant':float(con),'quadratic_plus_constant_interval':[float(linlo),float(linhi)],'quartic_interval':[float(ql),float(qu)],'quartic_parts':{k:[float(x)for x in v]for k,v in qparts.items()},'total_squared_interval':[float(lo),float(hi)],'true_score_gradient_error_upper':float(sqrtup(max(hi,F(0)))),'source_dependency_SHA256':hashlib.sha256(src.read_bytes()).hexdigest()}

# For any real t_k invariant under cubic group, exact stationary Gibbs IBP
# E Σ t_k [a0_k S_k-1+(1/6)X_-k (φ³)_k]=0. Subtract.
import numpy as np
import sys
orbit=lambda k:tuple(sorted(map(abs,k)))
orbits=sorted(set(map(orbit,W)));O=len(orbits)
idx={k:i for i,k in enumerate(orbits)}
counts=Counter(map(orbit,W));linear=defaultdict(F)
for k,v in lin.items():linear[orbit(k)]+=v
terms=[] # (original coef, lower, upper, vector of IBP coefficients)
for k in orbits:
 v=[F(0)]*O;v[idx[k]]=counts[k]*a0[k]
 terms.append((linear[k],PL[k],PU[k],v))
for roots,coef,l,h,mult in rows:
 v=[F(0)]*O
 denom=1
 for n in Counter(roots).values():denom*=factorial(n)
 for k in roots:v[idx[orbit(k)]]+=F(mult,denom)
 terms.append((coef,l,h,v))
# Upper of transformed polynomial: con + Σ t_k count_k + Σ [mid*(c-vt)+rad*|c-vt|].
# z_i>=|c_i-v_i t|. Numerical LP proposes ONLY coefficient weights.
n=len(terms);obj=np.zeros(O+n);obj[:O]=[counts[k]for k in orbits]
A=np.zeros((2*n,O+n));b=np.zeros(2*n)
for i,(c,l,h,v)in enumerate(terms):
 mid=(l+h)/2;rad=(h-l)/2
 obj[:O]-=float(mid)*np.array(v,dtype=float);obj[O+i]=float(rad)
 # c-vt <= z and -c+vt <= z
 A[2*i,:O]=-np.array(v,dtype=float);A[2*i,O+i]=-1;b[2*i]=-float(c)
 A[2*i+1,:O]=np.array(v,dtype=float);A[2*i+1,O+i]=-1;b[2*i+1]=float(c)
if '--propose' in sys.argv:
 from scipy.optimize import linprog
 res=linprog(obj,A_ub=A,b_ub=b,bounds=[(None,None)]*O+[(0,None)]*n,method='highs')
 assert res.success
 weights=[F(round(x*10**6),10**6)for x in res.x[:O]]
else:
 weights=list(map(F,["0","10984519/500000","833958751/500000","5269830251/1000000","33217743/31250","466919951/200000","586318961/200000","812461607/500000","2700629013/1000000","4390800343/1000000"]))
 assert len(weights)==O
def evaluate(weights):
 lo=hi=con+sum(counts[k]*weights[idx[k]]for k in orbits)
 for c,l,h,v in terms:
  z=c-sum(x*y for x,y in zip(v,weights))
  if z>=0:lo+=z*l;hi+=z*h
  else:lo+=z*h;hi+=z*l
 return lo,hi
base_lo,base_hi=evaluate([F(0)]*O)
assert base_hi==hi
cl,ch=evaluate(weights)
assert ch<F(23603,1000)**2
out['exact_Gibbs_control']={'weights_by_cubic_orbit':{str(k):str(weights[idx[k]])for k in orbits},'true_controlled_error_squared_interval':[float(cl),float(ch)],'true_controlled_gradient_error_upper':float(sqrtup(max(ch,F(0)))),'improvement_fraction':float(1-ch/base_hi),'source_identity':'Σ t_k E[a0_k S_k−1+(1/6)X_-k(φ³)_k]=0; exact rational weights, LP only proposes'}
print(json.dumps(out,indent=2))
