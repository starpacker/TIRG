"""Independent real Fourier-coordinate rational verification of centered odd clock."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import isqrt
import json
K=[k for k in product(range(-3,4),repeat=3) if sum(z*z for z in k)<=9]
zero=(0,0,0); neg=lambda k:tuple(-v for v in k)
pos=[k for k in K if k>zero]; coords=[(zero,0)]+[(k,i)for k in pos for i in (0,1)]
ind={v:i for i,v in enumerate(coords)};g=F('.02');c=F('.824')
q=lambda k:F('2.974')+9*sum(x*x for x in k)
var=[1/q(k)/(1 if k==zero else 2)for k,t in coords];weights=[1 if k==zero else 2 for k,t in coords]
def expand(k):
 if k==zero:return [(0,1,0)]
 j=k if k>zero else neg(k)
 return [(ind[j,0],1,0),(ind[j,1],0,1 if k>zero else -1)]
Ms=[defaultdict(F)for _ in coords]
# Z_k = real + i imag, build exact symmetric matrices on raw real/imag variables.
for j in K:
 for l in K:
  k=tuple(x+y for x,y in zip(j,l))
  if k not in K or k<zero:continue
  a=-9*g*sum(x*y for x,y in zip(j,l))-c/2
  for i,ar,ai in expand(j):
   for h,br,bi in expand(l):
    rr=ar*br-ai*bi; ii=ar*bi+ai*br
    if rr:Ms[ind[k,0]][i,h]+=a*rr
    if ii and k!=zero:Ms[ind[k,1]][i,h]+=a*ii
# verify symmetry, exact all real blocks and zero offdiagonal.
for M in Ms:
 assert all(M[h,i]==v for (i,h),v in list(M.items()))
for i,M in enumerate(Ms):
 for j,N in enumerate(Ms[:i]):
  tr=sum(v*N.get((h,k),0)*var[h]*var[k] for (k,h),v in M.items())
  assert tr==0
cov=[2*w*sum(x*x*var[i]*var[j]for (i,j),x in M.items())for w,M in zip(weights,Ms)]
S=defaultdict(F)
for w,M in zip(weights,Ms):
 rows=defaultdict(list)
 for (i,l),x in M.items():
  if x:rows[l].append((i,x))
 for l,R in rows.items():
  for i,x in R:
   for j,y in R:S[i,j]+=w*var[l]*x*y
assert all(i==j or x==0 for (i,j),x in S.items())
diag=[S[i,i]*var[i]for i in range(123)]
mu=sum(Ms[0].get((i,i),0)*var[i]for i in range(123))-c-c**3/6
v=sum(cov);varbound=2*sum(x*x for x in cov)+48*sum(x*x for x in diag)
def sqrtup(x):
 n=isqrt(x.numerator*10**80//x.denominator);return F(n+int(n*n*x.denominator<x.numerator*10**80),10**40)
sd=sqrtup(varbound)+2*abs(mu)*sqrtup(cov[0]);sec=v+mu**2
clock=F('.016')/2*(sec+F('.425192')*sd)
data=json.load(open('centered_sign_clock.json'))['centered']
assert abs(float(v)-data['gaussian_variance'])<1e-14
assert abs(float(varbound)-data['variance_centered_bound'])<1e-14
assert abs(float(clock)-data['sharp_true_mu_expected_clock_upper'])<1e-14
def up(x,k=15):
 n=-(-x.numerator*10**k//x.denominator);return str(n//10**k)+'.'+str(n%10**k).zfill(k)
out={'real_coordinate_count':len(coords),'off_diagonal_covariances_checked':123*122//2,'off_diagonal_diag_zero':True,'mean_abs_upper':up(abs(mu)),'variance_upper':up(v),'gaussian_fourth_variance_upper':up(varbound),'true_stationary_clock_expectation_upper':up(clock),'conditional_input_density_radius':'.425192'}
print(json.dumps(out,indent=2));open('audit_centered_sign_clock.json','w').write(json.dumps(out,indent=2)+'\n')
