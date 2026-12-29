"""Exact rational comparator + actual R3 power bounds, no physical data."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, comb, isqrt
from collections import defaultdict
import json
N=120
zero=F(0); one=F(1)
l=[F('11.974'),F('20.974'),F('47.974')]
q=[1/l[0],1/l[1],5/l[2]]
qm=max(q);d=[1-x/qm for x in q]
assert d[2]==0
dmax=max(d)
P={(1,0,1):F(2),(1,1,0):F(-1),(0,1,1):F(3)}
X={(1,0,0):F(1,2),(0,1,0):F(-1,2),(0,0,1):F(1,2)}
I={(1,1,1):F(1000)}
alpha={(0,0):F(1),(0,1):F('-.119'),(0,2):F('.009'),(1,0):F('1.377'),(1,1):F('.033'),(2,0):F('-7.054')}
def mul(a,b):
 out=defaultdict(F)
 for i,v in a.items():
  for j,w in b.items():out[tuple(x+y for x,y in zip(i,j))]+=v*w
 return {m:c for m,c in out.items() if c}
def powp(a,n):
 p={(0,0,0):one}
 for _ in range(n):p=mul(p,a)
 return p
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def scale(a,k):return (a[0]*k,a[1]*k) if k>=0 else (a[1]*k,a[0]*k)
def times(a,b):
 x=[u*v for u in a for v in b];return min(x),max(x)
def interval_sqrt(x, digits=20):
 s=10**digits; n=isqrt((x.numerator*s*s)//x.denominator)
 return F(n,s),F(n+1,s)
def arctan(x,n):
 vals=[(-1)**k*x**(2*k+1)/F(2*k+1) for k in range(n)]
 v=sum(vals); rem=x**(2*n+1)/F(2*n+1)
 return (v,v+rem) if n%2==0 else (v-rem,v)
pi=add(scale(arctan(F(1,5),40),16),scale(arctan(F(1,239),20),-4))
sqrtpi=(interval_sqrt(pi[0])[0],interval_sqrt(pi[1])[1])
sqrtq=interval_sqrt(1/qm)
@lru_cache(None)
def mon(m,den):
 # Uniform Dirichlet(1,1,1) exact positive binomial series with bounded tail.
 a,b,c=m; M=sum(m)
 base=F(2*factorial(a)*factorial(b)*factorial(c),factorial(M+2))
 # F(x)=(1-d_e*x)^(-a-1)(1-d_b*x)^(-b-1).
 Cprev=zero; C=one; coeff=one; fac=base; val=zero
 for n in range(N+1):
  val+=coeff*fac*C
  Cnext=(((n+a+1)*d[0]+(n+b+1)*d[1])*C-(n+a+b+1)*d[0]*d[1]*Cprev)/F(n+1)
  Cprev,C=C,Cnext
  coeff*=F(den+n,n+1)
  fac*=F(n+1,M+n+3)
 ratio=dmax*(den+N+1)/F(N+2)
 assert 0<=ratio<1
 tail=base*coeff*dmax**(N+1)/(1-ratio)
 # qmax^(-den), with exact half-root enclosure.
 qpow=qm**(-int(den))
 faciv=scale(sqrtq,qpow) if den.denominator==2 else (qpow,qpow)
 return times((val,val+tail),faciv)
def angular(poly,den,j):
 v=(zero,zero)
 phase=F(comb(2*j,j),4**j)
 for m,c in poly.items():
  coef=c*phase
  for i,k in enumerate(m):coef/=l[i]**k
  v=add(v,scale(mon(m,den),coef))
 return v
terms=[]
for (i,j),c in alpha.items():
 terms.append((F(3,2)+i+3*j,j,{m:v*c for m,v in mul(P,mul(powp(X,i),powp(I,j))).items()}))
mean=(zero,zero); ms=[(zero,zero)]*3; second=(zero,zero)
for den,j,p in terms:
 mean=add(mean,angular(p,den,j))
 for k in range(3):
  unit=tuple(int(i==k) for i in range(3))
  ms[k]=add(ms[k],angular(mul(p,{unit:one}),den,j))
 for den2,j2,p2 in terms:
  second=add(second,angular(mul(p,p2),den+den2,j+j2))
mean=times(mean,scale(sqrtpi,F(15,16)))
ms=[times(x,scale(sqrtpi,F(105,32))) for x in ms]
second=scale(second,3)
cs=[add(ms[i],scale(mean,-1/l[i])) for i in range(3)]
coeffs=[scale(cs[i],l[i]**2) for i in range(3)]
lo=[F('.083712')-1/l[0],F('.047734')-1/l[1],F('.020851')-1/l[2]]
hi=[F('.083830')-1/l[0],F('.047763')-1/l[1],F('.020855')-1/l[2]]
corrlo=sum(times(c,(a,b))[0] for c,a,b in zip(coeffs,lo,hi))
assert mean[0]>0
minabs=lambda x:0 if x[0]<=0<=x[1] else min(abs(x[0]),abs(x[1]))
resvarhi=second[1]-mean[0]**2-sum((minabs(c)*li)**2 for c,li in zip(cs,l))
assert resvarhi>0
sighi=F('.425192')
assert sighi*sighi>=F('.1807880010842570')
low=mean[0]+corrlo-sighi*interval_sqrt(resvarhi)[1]
# Rigorous obstruction in absence of actual powers.
lc=3*l[0]+2*l[1]
chi2=(lc-l[2])**2/(l[2]*(2*lc-l[2]))
assert chi2<F('.1807880010842570')
def outward(x, digits=15):
 q=10**digits
 return [str(F(x[0].numerator*q//x[0].denominator,q)),str(F(-((-x[1].numerator*q)//x[1].denominator),q))]
summary={"rigorous_interval_rational_outward":{"mean":outward(mean),"second":outward(second),"cross":[outward(x) for x in ms],"projection_coefficients":[outward(x) for x in coeffs]},"sigma_used":str(sighi),"scope":"actual R3 comparator + certified power intervals; only direct bare visible triad derivative divided by 18; not hidden correction or p_B asymptotic; no new physical data",
"coefficients":{str(k):str(v) for k,v in alpha.items()},"N":N,
"mean_interval":[float(x) for x in mean],"second_interval":[float(x) for x in second],
"cross_moment_intervals":[[float(y) for y in x] for x in ms],
"projection_coefficient_intervals":[[float(y) for y in x] for x in coeffs],
"actual_moment_correction_lower":float(corrlo),"residual_std_upper":float(interval_sqrt(resvarhi)[1]),
"direct_source_lower":float(low),"direct_source_lower_positive":low>0,
"direct_source_lower_certified_floor":str(low.numerator//(low.denominator//10**12)) if False else str(F(low.numerator*10**12//low.denominator,10**12)),
"triad_invariant_comparator_chi2_exact":str(chi2),"triad_invariant_comparator_chi2":float(chi2)}
print(json.dumps(summary,indent=2))
assert low>F('0.0004')
open("CERTIFICATE.json","w").write(json.dumps(summary,indent=2)+"\n")
