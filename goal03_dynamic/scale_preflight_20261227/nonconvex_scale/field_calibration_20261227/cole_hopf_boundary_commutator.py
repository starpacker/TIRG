"""Exact Gaussian normal-ordered Galerkin commutator cutoff boundary.
g_R^2=3/(2500 R), engineering K=9|k|². Not actual interacting RG."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict,Counter
from math import factorial
from pathlib import Path
import json
m=F(6547816333015511,2251799813685248)
def K(k):return 9*sum(v*v for v in k)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def run(R,k):
 W=tuple(w for w in product(range(-R,R+1),repeat=3)if K(w)<=9*R*R);WW=set(W)
 assert k in WW;g2=F(3,2500*R);lset=[l for l in W if sub(k,l)not in WW]
 # leading commutator sign included: -g² φ (I-P) |∇φ|², ∇φ² coefficient -9 p·r.
 coeff=defaultdict(int);lin=defaultdict(int);n=0
 for l in lset:
  q=sub(k,l)
  for p in W:
   r=sub(q,p)
   if r not in WW:continue
   v=9*sum(x*y for x,y in zip(p,r))
   if not v:continue
   t=tuple(sorted((l,p,r)));coeff[t]+=v;n+=1
   # Wick contractions where opposite high l and p/r leave k; p+r≠0.
   if tuple(-x for x in l)==p:lin[K(l)]+=v;assert r==k
   if tuple(-x for x in l)==r:lin[K(l)]+=v;assert p==k
 linval=g2*sum(F(v,K0+m)for K0,v in lin.items()) if False else g2*sum(F(v)/(K0+m)for K0,v in lin.items())
 # Group by shell eigenvalues after merging all duplicate ordered coefficients.
 masses=defaultdict(int);emin=None
 for t,c in coeff.items():
  if not c:continue
  shape=tuple(sorted(K(i)for i in t));fac=1
  for v in Counter(t).values():fac*=factorial(v)
  masses[shape]+=c*c*fac
  rate=sum(shape)+3*m
  if emin is None or rate<emin:emin=rate
  if not any(sub(k,l)not in WW for l in t):raise AssertionError('boundary word')
 var=F(0);hinv=F(0);poiss=F(0)
 for (a,b,c),v in masses.items():
  z=g2*g2*F(v)/((a+m)*(b+m)*(c+m));rate=a+b+c+3*m
  var+=z;hinv+=z/rate;poiss+=z/(rate*rate)
 # exact upper from symmetrization, |9 p·r|²<=Kp Kr, p=0/r=0 zero.
 up=6*g2*g2*len(W)*sum(F(1)/(K(l)+m)for l in lset)
 assert var<=up
 return dict(R=R,k=k,N=len(W),boundary_count=len(lset),ordered_nonzero=n,unique_words=len(coeff),shell_groups=len(masses),linear_counterterm_exact=str(linval),linear_counterterm=float(linval),normal_cubic_L2_sq=float(var),Hminus1_sq=float(hinv),Poisson_L2_sq=float(poiss),gaussian_Hminus1_times_R=float(hinv*R),gaussian_L2_sq_div_R=float(var/R),min_rate=float(emin),gaussian_L2_sq_bound=float(up))
def main():
 rows=[]
 for R in range(3,9):
  for k in ((1,0,0),(1,1,0),(1,2,0)):
   z=run(R,k);rows.append(z);print(R,k,z['linear_counterterm'],z['normal_cubic_L2_sq'],z['Hminus1_sq'],flush=True)
  Path('COLE_HOPF_BOUNDARY_COMMUTATOR.json').write_text(json.dumps(dict(scope='exact rational shell aggregation Gaussian high boundary normal cube, physical g² ∝1/R, not interacting or higher g',rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
