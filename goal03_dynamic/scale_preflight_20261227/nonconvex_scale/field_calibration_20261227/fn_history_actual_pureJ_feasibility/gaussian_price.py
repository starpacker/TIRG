"""Exact rational proper-match Hartree Gaussian price; no actual physical sampling."""
from itertools import product
from collections import defaultdict,Counter
from fractions import Fraction as F
from math import factorial,sqrt
import json
W=list(p for p in product(range(-3,4),repeat=3)if sum(x*x for x in p)<=9);WS=set(W);K=lambda p:9*sum(x*x for x in p)
a=F(2907814581572194,10**15);q=lambda p:K(p)+a;s=lambda p:1/q(p);neg=lambda p:tuple(-x for x in p)
sig=sum(map(s,W),F(0));r=a-sig/2
# Density upper bound exp(sig^2/4)<15, certify e^x upper via finite even positive Taylor+geom remainder.
x=sig*sig/4;t=F(1);S=t
for j in range(1,41): t*=x/j;S+=t
upper=S+(t*x/41)/(1-x/42);assert upper<15

def wicknorm(w):
 v=F(1)
 for p,m in Counter(w).items():v*=factorial(m)*s(p)**m
 return v

def sqrtiv(x,den=10**6):
 # exact integer sqrt on rational
 from math import isqrt
 k=isqrt((x.numerator*den*den)//x.denominator);return [str(F(k,den)),str(F(k+1,den))]
res={}
for i in [(1,1,0),(1,2,0)]:
 d=defaultdict(F)
 for j in [i,neg(i)]:
  for p in W:
   for q0 in W:
    l=tuple(x-y-z for x,y,z in zip(j,p,q0))
    if l not in WS:continue
    w=(p,q0,l); d[tuple(sorted((neg(j),)+w))]+=-F(1,6)
    for k,v in enumerate(w):
     if v==j:d[tuple(sorted(w[:k]+w[k+1:]))]+=-s(j)/6
 n2=sum((c*c*wicknorm(w)for w,c in d.items()),F(0));iv=sqrtiv(n2)
 res[str(i)]={'gamma_residual_L2_interval':iv,'actual_L2_upper_density_only':str(4*F(iv[1])),'actual_propagation_L2_upper_h_only':str(4*F(iv[1])/250)}
chi=defaultdict(F)
for p in W:
 for l in W:
  k=tuple(-x-y for x,y in zip(p,l))
  if k in WS:chi[tuple(sorted((p,l,k)))]+=-q(p)*(K(l)+K(k))/(q(p)+q(l)+q(k))
chi2=sum((c*c*wicknorm(w)for w,c in chi.items()),F(0));grad2=sum((c*c*wicknorm(w)*sum((q(p)for p in w),F(0))for w,c in chi.items()),F(0))
v2=F(0)
for p in W:
 terms=defaultdict(F)
 for l in W:
  k=tuple(x-y for x,y in zip(p,l))
  if k in WS:terms[tuple(sorted((l,k)))]+=-(K(l)+K(k))
 v2+=sum((c*c*wicknorm(w)for w,c in terms.items()),F(0))
j2=v2-grad2; h=F(1,250);he2=chi2+h*grad2/2;ho2=h*j2/2
out={'R':3,'modes':len(W),'gaussian_precision_a':str(a),'hartree_r_exact':str(r),'hartree_r_decimal':float(r),'u':1,'sigma2':float(sig),'actual_density_upper':'15','passive_power_residual':res,'gamma_global':{'chi_L2_interval':sqrtiv(chi2),'grad_chi_L2_interval':sqrtiv(grad2),'V_L2_interval':sqrtiv(v2),'j_L2_interval':sqrtiv(j2),'He_L2_interval':sqrtiv(he2),'Ho_L2_interval':sqrtiv(ho2),'HeHo_product_interval':sqrtiv(he2*ho2)}}
print(json.dumps(out,indent=2))
