"""Exact finite Galerkin quartic transport χ∞ cubic spectral ansatz.
Test whether (β−∇χ)·∇U4 identically zero; no physical simulation."""
from itertools import product,combinations,combinations_with_replacement
from fractions import Fraction as F
from collections import defaultdict,Counter
from pathlib import Path
import json
def K(p):return 9*sum(x*x for x in p)
def add(p,q):return tuple(a+b for a,b in zip(p,q))
def neg(p):return tuple(-a for a in p)
def run(R):
 W=sorted(p for p in product(range(-R,R+1),repeat=3)if K(p)<=9*R*R);d={p:i for i,p in enumerate(W)}
 keys=set()
 for p in W:
  for q in W:
   k=add(p,q)
   if k in d:keys.add(tuple(sorted((K(p),K(q),K(k)))))
 keys=sorted(keys);ix={k:i for i,k in enumerate(keys)};B={};ct=0;bad=None
 # exact rational elimination retain provenance of independent rows for contradiction.
 originals=[]
 for t in combinations_with_replacement(range(len(W)),4):
  k=neg(tuple(sum(W[i][j]for i in t)for j in range(3)))
  if k not in d or d[k]<t[-1]:continue
  x=t+(d[k],);a=defaultdict(F);rhs=F(0)
  for i,j in combinations(range(5),2):
   p,q=W[x[i]],W[x[j]];k0=add(p,q)
   if k0 not in d:continue
   a[ix[tuple(sorted((K(p),K(q),K(k0))))]]+=1
   rhs+=F(K(p)+K(q)-K(k0),2)
  if not a:continue
  eq=dict(a);orig=dict(a);r=rhs;ct+=1
  prov={len(originals):F(1)}
  originals.append(dict(word=[W[i]for i in x],coeff={str(i):str(c)for i,c in orig.items()},rhs=str(rhs)))
  # eliminate pivots, store only nonzero provenance for exact inconsistency
  for p in sorted(B):
   z=eq.pop(p,F(0))
   if not z:continue
   row,b0,pr=B[p]
   for k1,v in row.items():
    if k1==p:continue
    eq[k1]=eq.get(k1,F(0))-z*v
    if not eq[k1]:eq.pop(k1)
   r-=z*b0
   for o,v in pr.items():prov[o]=prov.get(o,F(0))-z*v
   prov={k1:v for k1,v in prov.items()if v}
  if not eq:
   if r:
    # independently re-evaluate contradiction from original linear constraints.
    aa=defaultdict(F);bb=F(0)
    for i,v in prov.items():
     for k1,w in originals[i]['coeff'].items():aa[k1]+=v*F(w)
     bb+=v*F(originals[i]['rhs'])
    assert all(v==0 for v in aa.values()) and bb==r
    bad=dict(nonzero_rhs=str(r),certificate=[dict(**originals[i],weight=str(v))for i,v in prov.items()]);break
   # discard dependent row, original id reused since no pivot provenance depends on it.
   originals.pop()
  else:
   p=min(eq);z=eq[p];B[p]=({k1:v/z for k1,v in eq.items()},r/z,{i:v/z for i,v in prov.items()})
 if bad:return dict(R=R,N=len(W),unknown_shell_triads=keys,constraints_seen=ct,rank=len(B),consistent=False,contradiction=bad)
 sol=[F(0)]*len(keys)
 for p in sorted(B,reverse=True):
  row,r,_=B[p];sol[p]=r-sum(v*sol[k]for k,v in row.items()if k!=p)
 return dict(R=R,N=len(W),unknown_shell_triads=keys,constraints_seen=ct,rank=len(B),consistent=True,particular_solution=list(map(str,sol)))
rows=[]
for R in (1,2,3):
 z=run(R);rows.append(z);print(R,z['N'],len(z['unknown_shell_triads']),z['constraints_seen'],z['rank'],z['consistent'],flush=True)
 if not z['consistent']:break
Path('QUARTIC_TRANSPORT_CUBIC_ANSATZ.json').write_text(json.dumps(dict(scope='exact rational constraints for shell-symmetric neutral cubic χ∞, finite Galerkin; inconsistency only excludes this polynomial ansatz, not transport integral',rows=rows),indent=2)+'\n')
