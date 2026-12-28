"""Exact Gaussian conditional ug current on candidate equilateral same-budget E.
No physical acquisitions. Full actual retained sphere and generator triad drift.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict,Counter
from math import factorial,prod
from pathlib import Path
import json
P=Path(__file__).parent
E=((1,1,0),(-1,0,1),(0,-1,-1));neg=lambda k:tuple(-v for v in k);V=tuple(sorted(E+tuple(map(neg,E))));VS=set(V)
add=lambda a,b:tuple(x+y for x,y in zip(a,b));sub=lambda a,b:tuple(x-y for x,y in zip(a,b));summ=lambda a:tuple(sum(v[j]for v in a)for j in range(3));sq=lambda a:sum(v*v for v in a)
m=F(6547816333015511,2251799813685248)
def solve(R,m):
 W=tuple(k for k in product(range(-R,R+1),repeat=3)if sq(k)<=R*R);WS=set(W);K={k:9*sq(k)for k in W};lam={k:m+K[k]for k in W};s={k:1/lam[k]for k in W}
 def coeff(k,q,l):
  # physical active B_k/g and Gaussian gradient correction from signed neutral triad.
  c=[F(K[q]+K[l]-K[k],2),F(K[k]+K[l]-K[q],2),F(K[k]+K[q]-K[l],2)]
  w=[lam[k],lam[q],lam[l]]
  return c[0]-sum(x*y for x,y in zip(c,w))/sum(w)
 D=defaultdict(F);stat=Counter()
 for k in V:
  for q in W:
   l=sub(k,q)
   if l not in WS:continue
   c=coeff(k,q,l)
   if not c:continue
   hs=[t for t in (q,l)if t not in VS];vs=[t for t in (q,l)if t in VS]
   if not hs:
    raise AssertionError(('visible Gaussian curl nonzero',k,q,l,c))
   if len(hs)==1:
    h=hs[0];v=vs[0];f=-c*s[h]/6
    for a,b in product(V,repeat=2):
     d=sub(sub(h,a),b)
     if d not in VS:continue
     w=(a,b,d);D[neg(k),tuple(sorted((v,)+w))]+=f;stat['one_hidden']+=1
     for i,z in enumerate(w):
      if z==neg(v):D[neg(k),tuple(sorted(w[:i]+w[i+1:]))]+=f*s[v]
   else:
    f=-c*s[q]*s[l]/2
    for a in V:
     b=sub(k,a)
     if b in VS:D[neg(k),tuple(sorted((a,b)))]+=f;stat['two_hidden']+=1
 D={x:c for x,c in D.items()if c}
 # δν covector D; divergence maps sorted Wick word to same word plus k.
 div=defaultdict(F)
 for (k,w),c in D.items():
  assert summ((k,)+w)==(0,0,0);div[tuple(sorted((k,)+w))]-=lam[k]*c
 # Solve S0 χ=δν D, then subtract covector derivative ∂_{X_k} χ.
 grad=defaultdict(F)
 for w,c in div.items():
  chi=-c/sum(lam[k]for k in w)
  for i,k in enumerate(w):grad[k,w[:i]+w[i+1:]]+=chi
 C={k:D.get(k,0)-grad.get(k,0)for k in set(D)|set(grad)};C={k:c for k,c in C.items()if c}
 div2=defaultdict(F)
 for (k,w),c in C.items():div2[tuple(sorted((k,)+w))]-=lam[k]*c
 assert all(c==0 for c in div2.values())
 assert all(C[neg(k),tuple(sorted(map(neg,w)))]==c for (k,w),c in C.items())
 n2=defaultdict(F)
 for (k,w),c in C.items():n2[len(w)]+=c*c*prod(s[i]**n*factorial(n)for i,n in Counter(w).items())
 out=dict(R=R,mass=str(m),visible=V,stats=dict(stat),raw_D_count=len(D),solenoidal_count=len(C),variance_by_degree={str(k):float(v)for k,v in n2.items()},coefficients=[dict(covector=k,word=w,value=str(c))for(k,w),c in sorted(C.items())])
 if C:
  (k,w),c=max(C.items(),key=lambda z:abs(z[1])*prod(s[i]**n*factorial(n)for i,n in Counter(z[0][1]).items()))
  mass=prod(s[i]**n*factorial(n)for i,n in Counter(w).items())
  out['witness']=dict(f_mode=neg(k),h_conjugate_word=tuple(map(neg,w)),degree_h=len(w),current_coefficient=str(c),Gaussian_pairing_ug=str(c*mass),float_pairing_ug=float(c*mass))
 return out
if __name__=='__main__':
 rows=[solve(R,m)for R in (2,3,4,5)]
 (P/'E_PROJECTED_UG.json').write_text(json.dumps(dict(scope='exact perturbative u*g projected visible current of actual Fourier generator at finite Gaussian reference; no fixed point claim, candidate E not frozen',rows=rows),indent=2)+'\n')
 for z in rows:print(z['R'],z['solenoidal_count'],z['variance_by_degree'],z.get('witness'),flush=True)
