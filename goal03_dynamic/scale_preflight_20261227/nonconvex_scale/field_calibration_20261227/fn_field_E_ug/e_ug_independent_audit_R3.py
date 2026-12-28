"""Independent exact direct ordered/multiset Wick audit of E projected current.
R2 actual Fourier sphere, no physical simulation.
"""
from e_projected_ug import *
from e_finite_lag_ug import solve_lag,mass,mult
from itertools import combinations_with_replacement,combinations,permutations
from functools import lru_cache
R=3;W=tuple(k for k in product(range(-R,R+1),repeat=3)if sq(k)<=R*R);WS=set(W);K={k:9*sq(k)for k in W};lam={k:m+K[k]for k in W};s={k:1/lam[k]for k in W}
def cbar(k,q,l):
 c=[F(K[q]+K[l]-K[k],2),F(K[k]+K[l]-K[q],2),F(K[k]+K[q]-K[l],2)]
 w=[lam[k],lam[q],lam[l]]
 v=[p-sum(x*y for x,y in zip(c,w))/sum(w)for p in c];assert sum(p*q for p,q in zip(v,w))==0
 return v[0]
@lru_cache(None)
def product_wick(a,b):
 out=defaultdict(F)
 for r0 in range(min(len(a),len(b))+1):
  for I in combinations(range(len(a)),r0):
   for J in combinations(range(len(b)),r0):
    for jj in permutations(J):
     if all(a[i]==neg(b[j])for i,j in zip(I,jj)):
      w=tuple(sorted(tuple(a[i]for i in range(len(a))if i not in I)+tuple(b[j]for j in range(len(b))if j not in J)))
      out[w]+=prod(s[a[i]]for i in I)
 return dict(out)
# Build full zero-momentum normal-ordered quartic tensor from all sorted words.
U=defaultdict(list);nu=0
for v0 in combinations_with_replacement(W,3):
 q=neg(summ(v0))
 if q not in WS or q<v0[-1]:continue
 w=v0+(q,)
 h=tuple(t for t in w if t not in VS);v=tuple(t for t in w if t in VS)
 U[h].append((v,mult(w)/24));nu+=1
# Independent A_k normal-order sorted quadratic words and exact product.
A={k:defaultdict(F)for k in V}
for k in V:
 for w in combinations_with_replacement(W,2):
  if summ(w)==k:A[k][w]=mult(w)*cbar(k,*w)
D=defaultdict(F);pairs=0
for k,dd in A.items():
 for w,c in dd.items():
  if not c:continue
  h=tuple(t for t in w if t not in VS);v=tuple(t for t in w if t in VS)
  assert h
  H=tuple(sorted(map(neg,h)));cov=prod(s[t]**n*factorial(n)for t,n in Counter(h).items())
  for v2,b in U[H]:
   for z,q in product_wick(v,v2).items():D[neg(k),z]-=c*b*cov*q;pairs+=1
# Independent Hodge complement using curl gradient condition, exact signs.
div=defaultdict(F)
for (k,w),c in D.items():div[tuple(sorted(w+(k,)))]-=lam[k]*c
G=defaultdict(F)
for w,c in div.items():
 u=-c/sum(lam[k]for k in w)
 for k,n0 in Counter(w).items():
  q=list(w);q.remove(k);G[k,tuple(q)]+=n0*u
C={k:D.get(k,0)-G.get(k,0)for k in set(D)|set(G)};C={k:c for k,c in C.items()if c}
ref=solve(R,m);refc={(tuple(q['covector']),tuple(map(tuple,q['word']))):F(q['value'])for q in ref['coefficients']};assert C==refc
# Direct full normal-product Vh and A0h, no special reduced contraction formulas.
f=neg(E[0]);h=(E[0],E[0],E[1],E[2]);Ah=defaultdict(F);Vh=defaultdict(F)
for i,z in enumerate(h):
 rem=h[:i]+h[i+1:]
 for w,c in A[z].items():
  if c:
   for q,v in product_wick(rem,w).items():
    if len(q)==3:Ah[q]+=c*v
 for w in combinations_with_replacement(W,3):
  if summ(w)!=z:continue
  c=-mult(w)/6
  for q,v in product_wick(rem,w).items():
   if len(q)==2:Vh[q]+=c*v
M=defaultdict(F);N0=defaultdict(F)
for w,c in Ah.items():M[sum(lam[k]for k in w)]-=c*mult(w)/6*mass(w,s)
for w,c in Vh.items():N0[sum(lam[k]for k in w)]+=c*A[f][tuple(sorted(map(neg,w)))]*mass(w,s)
z=solve_lag(R,m)
assert {str(k):str(v)for k,v in M.items()if v}==z['A0h_Vf_spectrum']
assert {str(k):str(v)for k,v in N0.items()if v}==z['Vh_A0f_spectrum']
out=dict(scope='Independent exact direct normal-order quartic tensor and all cross matchings on R3 sphere; projected coefficient, divergence signs and reduced spectral contractions verified',modes=len(W),quartic_words=nu,hidden_matching_terms=pairs,projected_nonzero_count=len(C),spectral_M_count=sum(bool(v)for v in M.values()),spectral_N_count=sum(bool(v)for v in N0.values()),all_exact_equal=True)
(P/'E_UG_DIRECT_AUDIT_R3.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
