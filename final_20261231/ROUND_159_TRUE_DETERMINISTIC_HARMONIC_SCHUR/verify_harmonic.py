"""Exact rational comparisons; no physical samples."""
from fractions import Fraction as F
s,k,b,rho,eps=map(F,['.1','.98','.02','.01','.5'])
a2=F('.0972');d=9-6*a2/s;alpha=(1-4*s)/6
gamma=b*(s/6)/(b+6*a2/s);dL=d-gamma*(6**2*a2/s**2)
assert dL>0
def A(beta):return (1-s)*((d-b)*k*k-beta-rho)
def Z(beta):return F('1.04')+6*beta
def H(A,z,variance):return A*alpha*z*z/(A*z+alpha*variance)
gaps=[]
for j in range(625):
 lo,hi=F(j,4000),F(j+1,4000)
 z=Z(lo);v=F('12.5');gap=H(A(hi),z,v)-hi
 assert gap>0
 gaps.append(gap)
print("625/625 deterministic harmonic threshold intervals through beta=.15625: lowest certified gap",float(min(gaps)))
for beta in [F('.15625'),F('.234')]:
 z=Z(beta);aa=A(beta);bound=H(aa,z,F('12.5'));t=1/(aa+bound)
 print("beta",float(beta),"A",float(aa),"bound",float(bound),"margin",float(bound-beta),"extra projection fluctuation threshold", float(max(0,beta-bound)*t*t/aa))
 # harmonic scalar moments-only best s obstruction for deep beta
 if beta==F('.234'):
  upper=F(0);start=F('.0648');stop=F('.25');n=1852
  for j in range(n):
   lo=start+(stop-start)*j/n;hi=start+(stop-start)*(j+1)/n
   aa=(1-hi)*(9-6*a2/hi-beta)
   al=(1-4*lo)/6
   if aa>0:
    candidate=aa*al*z*z/(aa*z+al*F('12.5'))
    upper=max(upper,candidate)
  assert (9-beta)*F('.25')**2<6*a2 # A(s) increasing
  assert upper<F('.2071')
  print("Deep beta scalar harmonic X^2-only moment bound even optimized <=",float(upper))
