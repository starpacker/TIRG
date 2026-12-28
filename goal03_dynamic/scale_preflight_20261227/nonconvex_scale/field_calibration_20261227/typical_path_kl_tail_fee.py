"""Pure exact stationary model mathematics, frozen 5-frame detector, no acquisition.
Upper for rare-path contribution to observed KL via reverse-path Gaussian coupling."""
from fractions import Fraction as F
from decimal import Decimal,localcontext,ROUND_CEILING
import json
c=F(4757,30000);gamma=c/24;theta=9*gamma/10;T=F(16,1000);nlo=F(223,1000000)
def ex(x,N=768):
 v=s=F(1)
 for k in range(1,N+1):v=v*x/k;s+=v
 return 1/s
def fmt(q):
 with localcontext() as ctx:
  ctx.prec=18;ctx.rounding=ROUND_CEILING
  return str(Decimal(q.numerator)/Decimal(q.denominator))
rows=[]
for R in range(3,7):
 M=ex(39*theta*R**3)*(684*theta*R**5+152*theta*R**2+109744*theta**2*R**5);ev=1+1/(40*(gamma-theta)*R**3)
 for a in (23,24,25,26):
  eps=ex(theta*R**3*(a*a-400))*(ev+T*M);excess=ex(gamma*R**3*(a*a-400))/(2*a*gamma*R**3)**2
  rare=10*R/nlo*(a*eps+excess)
  rows.append(dict(R=R,a=a,path_prob_upper=fmt(eps),expected_radial_excess_upper=fmt(excess),rare_KL_upper_nat=fmt(rare),rare_KL_upper_micro_nat=fmt(rare*10**6)))
print(json.dumps(dict(scope='actual stationary broad physical parameter package; convex split by reversal-invariant global path radial gate; rare-component observed KL contribution via actual reversed latent path paired Gaussian, no typical-component bound',n_min_lower=str(nlo),terms=769,rows=rows),indent=2))
