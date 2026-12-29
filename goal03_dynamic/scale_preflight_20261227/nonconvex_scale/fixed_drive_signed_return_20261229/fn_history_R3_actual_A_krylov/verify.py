from itertools import product
from collections import defaultdict,Counter
from fractions import Fraction as F
from math import factorial,isqrt
import json
W=[p for p in product(range(-3,4),repeat=3) if sum(x*x for x in p)<=9]
WS=set(W);K=lambda p:9*sum(x*x for x in p)
neg=lambda p:tuple(-x for x in p)
add=lambda p,q:tuple(x+y for x,y in zip(p,q))
sub=lambda p,q:tuple(x-y for x,y in zip(p,q))
a=F(5,2);r=F(1);u=F(1)
s=lambda p:1/(K(p)+a)
sr=lambda p:1/(K(p)+r)
sig=sum(map(s,W),F(0));sigr=sum(map(sr,W),F(0))
d=r-a+sig/2
assert d>0
# Centered density tilt Wpot=:phi^4:/24+d :Z:/2.
# pointwise lower Wpot >= -(3/2)(a-r)^2 - sig^2/8 -(r-a)*sig/2.
C=F(3,2)*(a-r)**2+sig**2/8+(r-a)*sig/2
def expupper(x,n=40):
 term=F(1);ans=term
 for k in range(1,n+1):term*=x/k;ans+=term
 assert x<n+2
 return ans+(term*x/(n+1))/(1-x/(n+2))
density=expupper(C)
assert density<10
pair=defaultdict(F)
for p in W:
 for q in W: pair[add(p,q)]+=s(p)*s(q)
W4norm2=sum(x*x for x in pair.values())/24
Znorm2=2*sum(s(p)**2 for p in W)
Wnorm2=W4norm2+d*d*Znorm2/4
Zupper=1+(density-1-C)/C**2*Wnorm2
chisq_upper=(expupper(2*C)-1-2*C)/C**2*Wnorm2
# Gaussian D=L_mu-L_gamma drift difference dX + :phi^3:/6 vector norm
Dnorm2=d*d*sig
for z,v in pair.items():
 c=sum((s(k) for k in W if add(z,k) in WS),F(0))
 Dnorm2+=v*c/6
def wicknorm(w):
 v=F(1)
 for p,m in Counter(w).items():v*=factorial(m)*s(p)**m
 return v
charge=(2,2,0)
pairs=[(p,sub(charge,p)) for p in W if sub(charge,p) in WS and p<=sub(charge,p)]
def residual(p,q):
 # (L_mu+lambda_gamma) X_p X_q
 coeff=defaultdict(F); coeff[tuple(sorted((p,q)))]+=-2*d
 for i,j in [(p,q),(q,p)]:
  for k in W:
   for l in W:
    m=sub(sub(i,k),l)
    if m not in WS:continue
    word=(k,l,m)
    coeff[tuple(sorted((j,)+word))]+=-F(1,6)
    for idx,v in enumerate(word):
     if v==neg(j):coeff[tuple(sorted(word[:idx]+word[idx+1:]))]+=-s(j)/6
 n2=sum((v*v*wicknorm(w) for w,v in coeff.items()),F(0))
 grad2=sum((v*v*wicknorm(w)*sum((K(k)+a for k in w),F(0)) for w,v in coeff.items()),F(0))
 return n2,grad2
def sqrtup(x,D=10**8):
 return F(isqrt((x.numerator*D*D)//x.denominator)+1,D)
def sqrtlo(x,D=10**8):
 return F(isqrt((x.numerator*D*D)//x.denominator),D)
def dec(x):return float(x)
# For any charge-quadratic F, E_gamma[|F|^2 Wpot]/E_gamma|F|^2 bounded by
# rank-one W4 matrix and diagonal W2 contribution exact.
gramW=sum(s(p)*s(q)/(2 if p==q else 1) for p,q in pairs)+max(d*(s(p)+s(q)) for p,q in pairs)
gramlower=1/(expupper(gramW)*Zupper)
# True Gram upper <= diag g_r using anisotropic even Poincare; K exact diagonal
# E S_p lower via true Fisher + E Z<=sigr
sl=lambda p:1/(K(p)+r+sigr/2)
Klo=[];Khi=[];GramG=[];GramR=[];Rnorms=[]; rows=[]
for p,q in pairs:
 G=(2 if p==q else 1)*s(p)*s(q);Gr=(2 if p==q else 1)*sr(p)*sr(q)
 Kl=(4*sl(p) if p==q else sl(p)+sl(q))
 Kh=(4*sr(p) if p==q else sr(p)+sr(q))
 R2,Rgrad2=residual(p,q)
 Klo.append(Kl);Khi.append(Kh);GramG.append(G);GramR.append(Gr);Rnorms.append(R2/G)
 if {p,q}=={(1,0,0),(1,2,0)} or p==q==(1,1,0):
  h=F(1,250);first=h*sqrtup(10*R2);second=F(27,2)*h*h*sqrtup(10*Dnorm2*Rgrad2)
  rows.append({'pair':[p,q],'gaussian_lambda':dec(K(p)+K(q)+2*a),'R_L2_lower':dec(sqrtlo(R2)),'R_L2_upper':dec(sqrtup(R2)),'grad_R_L2_upper':dec(sqrtup(Rgrad2)),'first_raw_fee':dec(first),'one_OU_correction_fee':dec(second),'first_raw_rational':str(first),'one_OU_rational':str(second)})
# normalized residual op bound by trace of Cauchy, no actual Gram needed beyond lower.
kappa2=10*sum(Rnorms)/gramlower
# compensated Gaussian score cubic and residual j (constant field component gradient cancels in j)
chi=defaultdict(F)
for p in W:
 for l in W:
  k=neg(add(p,l))
  if k in WS:chi[tuple(sorted((p,l,k)))]+=-(K(p)+a)*(K(l)+K(k))/(K(p)+K(l)+K(k)+3*a)
chi2=sum(c*c*wicknorm(w) for w,c in chi.items())
grad2=sum(c*c*wicknorm(w)*sum(K(p)+a for p in w) for w,c in chi.items())
v2=F(0)
for p in W:
 terms=defaultdict(F)
 for l in W:
  k=sub(p,l)
  if k in WS: terms[tuple(sorted((l,k)))]+=-K(l)-K(k)
 v2+=sum(c*c*wicknorm(w) for w,c in terms.items())
j2=v2-grad2
assert j2>=0
out={'R3_modes' :len(W),'actual_r':1,'gauss_a':'5/2','sigma2':dec(sig),'d':dec(d),'density_upper_cert':dec(density),'density_chisq_upper':dec(chisq_upper),'gauss_j_L2_upper':dec(sqrtup(j2)),'true_score_gradient_error_cap':dec(sqrtup(10*j2)),'W_L2_upper':dec(sqrtup(Wnorm2)),'Zupper':dec(Zupper),'D_norm_upper':dec(sqrtup(Dnorm2)),'quadratic_charge':charge,'basis_pairs':len(pairs),'gram_W_bound':dec(gramW),'gram_lower_factor':dec(gramlower),'ritz_lambda_lower':dec(min(Kl/Gr for Kl,Gr in zip(Klo,GramR))),'ritz_lambda_upper':dec(max(Kh/G for Kh,G in zip(Khi,GramG))/gramlower),'residual_op_upper':dec(sqrtup(kappa2)),'ritz_two_sided_relative_error_bound_h':dec(F(1,2)*F(1,250)**2*kappa2),'closure_rows':rows}
Fa=(1,0,0);Fc=(1,2,0);Fb=(1,1,0)
upper_normprod=sqrtup(sr(Fa)*sr(Fc)*2*sr(Fb)**2)
out['closure_ritz_pair_abs_error_upper']=dec(F(1,2)*F(1,250)**2*kappa2*upper_normprod)
uF=sr(Fa)*sr(Fc)/(s(Fa)*s(Fc));uG=(sr(Fb)/s(Fb))**2
# Both +/- 0.1 normalized offdiagonals feasible in the Loewner-only Gram bracket,
# with midpoint diagonal. Each half-margin exceeds 0.1.
assert (min(uF,uG)-gramlower)/2>F(1,10)
out['closure_gram_normalized_upper_ratios']=[dec(uF),dec(uG)]
out['loewner_only_permitted_offdiag_both_signs']='±0.1'
# Conservative rational audit guards for report.
assert density < F(9665,1000) and chisq_upper < F(6181,10000)
assert gramlower > F(8657,10000) and Zupper < F(1045,1000)
assert min(Kl/Gr for Kl,Gr in zip(Klo,GramR))>F(2464,100)
assert max(Kh/G for Kh,G in zip(Khi,GramG))/gramlower < F(21808,100)
assert kappa2 < F(28693,1000)**2
assert F(1,2)*F(1,250)**2*kappa2 < F(6587,1000000)
assert F(1,2)*F(1,250)**2*kappa2*upper_normprod < F(23,10**6)
assert 10*j2 < F(164753,1000)**2
out['exact_guards']='PASS'
out['exact_gram_lower_factor']='rational from above finite series (large)' 
print(json.dumps(out,indent=2))
