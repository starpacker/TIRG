"""Actual R3 true passive Bochner residual matrix via static quartic intervals.
Uses previously certified W_i L4 cubic orbit caps and exact refined power bounds.
No physical samples. Every non-power closure uses exact charge-specific IBP.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import product,combinations,combinations_with_replacement
from functools import lru_cache
from math import isqrt
import runpy,contextlib,io,json,hashlib
root=Path(__file__).resolve().parent.parent
src=Path(__file__).with_name('LEDGER.json'); data=json.loads(src.read_text())
pairs=[tuple(tuple(p)for p in pair)for pair in data['basis_pairs']]
cap={eval(k,{'__builtins__':{}},{}):F(v)for k,v in data['caps_by_cubic_orbit'].items()}
ref=root/'tirg_actual_passive_charge_schur_moments/refine.py'
with contextlib.redirect_stdout(io.StringIO()): rr=runpy.run_path(str(ref))
W=rr['ks'];WS=set(W);cv=rr['cov2'];PU=rr['PU'];PL={k:rr['floor'](1/(rr['a'][k]+rr['u']*rr['zU']/2))for k in W}
a=rr['a'];sr=lambda k:1/a[k];m=F(5,2);s=lambda k:1/(a[k]+m-1)
neg=lambda p:tuple(-x for x in p);add=lambda p,q:tuple(x+y for x,y in zip(p,q));sub=lambda p,q:tuple(x-y for x,y in zip(p,q))
orb=lambda k:tuple(sorted(map(abs,k)));w=lambda k:cap[orb(k)]
def sqrtup(x,n=10**8):return F(isqrt((x.numerator*n*n)//x.denominator)+1,n)
def outward(x,up=False,n=16):
 D=10**n;num=(-(-x.numerator*D//x.denominator) if up else x.numerator*D//x.denominator)
 assert (F(num,D)>=x if up else F(num,D)<=x)
 sg='-' if num<0 else '';mag=abs(num);return sg+str(mag//D)+'.'+str(mag%D).zfill(n)
def iv(lo,hi):
 assert lo<=hi
 return [outward(lo),outward(hi,True)]
varS={p:(2 if p==(0,0,0) else 1)*sr(p)*PU[p] for p in W}
varZ=2*sum(sr(p)*PU[p]for p in W)
@lru_cache(None)
def pwprod(p,q):
 if p in (q,neg(q)):
  return PL[p]**2,PU[p]**2+varS[p]
 # actual weighted Gibbs IBP with W=S_q, physical a_i and conditional Z.
 def low(i,j):
  Zweighted=rr['zU']+sqrtup(varS[j]*varZ)/PL[j]
  return PL[j]/(a[i]+Zweighted/2)
 lo=max(low(p,q),low(q,p));hi=(sr(p)*PU[q]+sr(q)*PU[p])/2
 assert lo<=hi
 return lo,hi
stat={'power':0,'closure_negative':0,'closure_unresolved':0}
@lru_cache(None)
def quartic(roots):
 # roots total charge zero, sorted and conjugation canonical
 assert all(sum(p[k]for p in roots)==0 for k in range(3))
 for i,j in combinations(range(4),2):
  if roots[i]==neg(roots[j]):
   rem=[k for k in range(4)if k not in (i,j)]
   assert roots[rem[0]]==neg(roots[rem[1]])
   stat['power']+=1
   return pwprod(roots[i],roots[rem[0]])
 Aup=sum(1-PL[k]/s(k)for k in roots);Alo=sum(1-PU[k]/s(k)for k in roots)
 Bup=sum(cv[add(roots[0],roots[k])]/4 for k in (1,2,3))
 Cup=F(0)
 for i,j in combinations(range(4),2):
  rem=[k for k in range(4)if k not in (i,j)]
  Cup+=sqrtup(cv[add(roots[i],roots[j])]/4)*w(roots[rem[0]])*w(roots[rem[1]])
 Dup=F(1);prod=F(1)
 for k in roots:Dup*=w(k);prod*=s(k)
 lo=prod*(-1+Alo-Cup-Dup);hi=prod*(-1+Aup+Bup+Cup+Dup)
 stat['closure_negative' if hi<0 else 'closure_unresolved']+=1
 return lo,hi
def canonical(roots):
 return min(tuple(sorted(roots)),tuple(sorted(map(neg,roots))))
def bochner(i,j):
 lo=hi=F(0);p,l=pairs[i]
 if i==j:
  # Hessian Hilbert-Schmidt norm and quadratic Hessian diagonal term.
  if p==l:
   lo=4+4*a[p]*PL[p];hi=4+4*a[p]*PU[p]
  else:
   lo=2+a[p]*PL[l]+a[l]*PL[p];hi=2+a[p]*PU[l]+a[l]*PU[p]
 powerlo=powerhi=clo=chi=F(0)
 for k,l in [pairs[i],pairs[i][::-1]]:
  for m,s0 in [pairs[j],pairs[j][::-1]]:
   q=sub(m,k)
   for t in W:
    v=sub(q,t)
    if v not in WS:continue
    roots=canonical((neg(l),s0,t,v));u0,u1=quartic(roots)
    if any(roots[o]==neg(roots[p])for o,p in combinations(range(4),2)):
     powerlo+=u0/2;powerhi+=u1/2
    else:clo+=u0/2;chi+=u1/2
 return lo+powerlo+clo,hi+powerhi+chi,(powerlo,powerhi,clo,chi)
N=len(pairs);ia=pairs.index(((1,0,0),(1,2,0)));ib=pairs.index(((1,1,0),(1,1,0)))
lo,hi,parts=bochner(ia,ib)
print('target M_fg interval',iv(lo,hi),'parts power/closure',iv(*parts[:2]),iv(*parts[2:]),flush=True)
mat=[[None]*N for _ in range(N)];counts={}
for i,j in combinations_with_replacement(range(N),2):
 lo0,hi0,_=bochner(i,j)
 mat[i][j]=mat[j][i]=iv(lo0,hi0)
 if i!=j:
  status='positive' if lo0>0 else ('negative' if hi0<0 else 'unresolved')
  counts[status]=counts.get(status,0)+1
out={'scope':'actual passive Bochner Ritz raw A f inner products, not signed residual coupling alone','Gram_ledger_SHA256':hashlib.sha256(src.read_bytes()).hexdigest(),'refined_dependency_SHA256':hashlib.sha256(ref.read_bytes()).hexdigest(),'unique_quartic_counts':stat,'offdiag_counts':counts,'target_indices':[ia,ib],'target_interval':iv(lo,hi),'target_power_contribution':iv(*parts[:2]),'target_closure_contribution':iv(*parts[2:]),'matrix_intervals':mat}
Path(__file__).with_name('BOCHNER.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items()if k!='matrix_intervals'},indent=2))
