"""Exact Gaussian sign-odd drift decomposition at original 123-real-mode finite box.
This is a reference-geometry screening only; not passive/true path calibration."""
from fractions import Fraction as F
from itertools import product
from decimal import Decimal,getcontext
from math import isqrt
import json
getcontext().prec=50
ks=[k for k in product(range(-3,4),repeat=3)if sum(x*x for x in k)<=9]
assert len(ks)==123
K={k:9*sum(x*x for x in k) for k in ks}
c=F('.824');g=F('.02');T=F('.016')
def calculate(mass,c):
 q={k:mass+K[k] for k in ks}
 cc=lambda j,k:-g*9*sum(x*y for x,y in zip(j,k))-c/2
 mu=sum(cc(j,tuple(-x for x in j))/q[j]for j in ks)-c-c**3/6
 cov={k:F()for k in ks}; diag={k:F()for k in ks}
 for j in ks:
  for l in ks:
   k=tuple(x+y for x,y in zip(j,l))
   if k in K:
    w=cc(j,l)**2/(q[j]*q[l]);cov[k]+=2*w;diag[j]+=w
 var=sum(cov.values());sec=mu*mu+var
 # degree two vector polynomial L4 <=3 * L2, using scalar Gaussian hypercontractivity + norm Minkowski. 
 # For constant separated, ||G||L4^2 <= (|mu|+3 sqrt(var))^2, or 9*sec.
 cap=9*sec
 # For mean-zero real vector of quadratic forms Q_i, matrices B_i in whitened real coordinates,
 # var(sum_i Q_i^2)=2 tr(Cov(Q)^2)+32 tr[(sum_i B_i^2)^2]+16 sum_ij tr(B_i B_j B_i B_j).
 # <=2 sum_i Cov_i^2+48 sum_i diag_i^2. Translation commutation makes both diagonals exact.
 assert sum(diag.values())==var/2
 varbound=2*sum(x*x for x in cov.values())+48*sum(x*x for x in diag.values())
 def rsqrt(x):
  scale=10**40;n=isqrt(x.numerator*scale*scale//x.denominator)
  return F(n+int(n*n*x.denominator<x.numerator*scale*scale),scale)
 sd=rsqrt(varbound)+2*abs(mu)*rsqrt(cov[(0,0,0)])
 mu_bound=sec+F('.425192')*sd
 def v(x):return float(x)
 return {'mass':v(mass),'shift':v(c),'mean_zero':v(mu),'mean_sq':v(mu*mu),'gaussian_variance':v(var),'gaussian_second':v(sec),'gaussian_expected_clock':v(T*sec/2),'gaussian_mu_second_transfer_using_radius_.425192':v(sec+F('.425192')*cap),'gaussian_mu_clock_transfer':v(T*(sec+F('.425192')*cap)/2),'variance_centered_bound':v(varbound),'std_raw_second_bound':v(sd),'sharp_true_mu_second_upper':v(mu_bound),'sharp_true_mu_expected_clock_upper':v(T*mu_bound/2),'shellvar':{str(k):v(sum(cov[j]for j in ks if K[j]==k))for k in sorted(set(K.values()))}}
result={'centered':calculate(F('2.974'),c),'unshifted_same_q':calculate(F('2.974'),F(0)),'even_drift_gaussian_curvature_only':calculate(1+c*c/2,c)}
print(json.dumps(result,indent=2));open('centered_sign_clock.json','w').write(json.dumps(result,indent=2)+'\n')
