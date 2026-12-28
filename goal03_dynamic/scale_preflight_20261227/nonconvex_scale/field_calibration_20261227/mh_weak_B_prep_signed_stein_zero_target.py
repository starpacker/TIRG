"""Zero-mode true Gibbs integration-by-parts control for frozen trial h F.
Polynomial identity exact; coefficients from frozen floats, guarded replay."""
from collections import defaultdict,Counter
from pathlib import Path
from math import sqrt
import numpy as np,json
from mh_augmented_direction_covariance import W,K,ix
from mh_weak_B_prep_signed_trial_export_target import *
def read(path):
 p={}
 for l in Path(path).read_text().splitlines()[1:]:
  a=l.split();d=int(a[0]);p[tuple(map(int,a[1:1+d]))]=(float(a[6]),float(a[7]))
 return p
def write(path,p):
 with Path(path).open('w')as f:
  print(len(p),file=f)
  for t,(v,a)in p.items():print(len(t),*(list(t)+[0]*(5-len(t))),format(v,'.17g'),format(a,'.17g'),file=f)
def main():
 H=read('MH_PREP_SIGNED_H.txt');P=read('MH_PREP_SIGNED_F.txt');s=1/(K+TARGET);M=s.sum();lam=1+M/2;coef,ab=H[(61,)];k=coef/(math.sqrt(s[61])*lam)
 # Add k [∂_0 F−G_0 F]; cancels existing degree1 under nu, exactly zero in μ.
 h=defaultdict(lambda:[0.,0.])
 for t,(v,a)in H.items():h[t][0]+=v;h[t][1]+=a
 h[(61,)][0]-=k*lam*math.sqrt(s[61]);h[(61,)][1]+=abs(k*lam*math.sqrt(s[61]))
 for i,p in enumerate(W):
  for j,q in enumerate(W):
   l=ix.get(tuple(-p-q))
   if l is None:continue
   c=-k/6*math.sqrt(s[i]*s[j]*s[l]);t=tuple(sorted((i,j,l)));h[t][0]+=c;h[t][1]+=abs(c)
 deriv=defaultdict(lambda:[0.,0.])
 for t,(v,a)in P.items():
  m=t.count(61)
  if m:
   z=list(t);z.remove(61);z=tuple(z);c=k*m/math.sqrt(s[61]);deriv[z][0]+=c*v;deriv[z][1]+=abs(c)*a
 write('MH_PREP_SIGNED_H_STEIN.txt',h);write('MH_PREP_SIGNED_F_STEIN_OFFSET.txt',deriv)
 def norm0(p):
  from math import factorial
  return sqrt(sum(v*v*math.prod(factorial(n)for n in Counter(t).values())for t,(v,a)in p.items()))
 print(dict(lambda_=lam,k=k,Hnorm=norm0(H),Hstein_norm=norm0(h),offset_norm=norm0(deriv),h1=H[(61,)],h1after=h[(61,)]),flush=True)
if __name__=='__main__':main()
