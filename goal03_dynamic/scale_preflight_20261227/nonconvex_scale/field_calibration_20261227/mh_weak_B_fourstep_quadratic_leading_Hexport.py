"""Export physical gradient of exact frozen H, no fitting."""
from mh_weak_B_prep_signed_stein_exact_export import exact_H
from mh_weak_B_four_step_charged import *
from mpmath import mp
from fractions import Fraction as F
from collections import defaultdict
mp.dps=70
tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz')
H=exact_H(tr);s=[1/(F(int(k))+F(17,10)) for k in K]
def mpq(x):return mp.mpf(x.numerator)/x.denominator
R=defaultdict(lambda:mp.mpf(0));B=defaultdict(lambda:mp.mpf(0))
def add(t,c):
 t=tuple(sorted(t));R[t]+=c;B[t]+=abs(c)
for t,c in H.items():
 sc=mpq(c)/mp.sqrt(mpq(math.prod(s[i]for i in t)))
 add(t,sc)
 if len(t)==3:
  for j,i in enumerate(t):
   if t[(j+1)%3]+t[(j+2)%3]==122:add((i,),-sc*mpq(s[t[(j+1)%3]]))
D=defaultdict(lambda:mp.mpf(0));E=defaultdict(lambda:mp.mpf(0))
for t,c in R.items():
 for j,i in enumerate(t):
  u=(122-i,t[:j]+t[j+1:]);D[u]+=c;E[u]+=B[t]
with open('MH_WEAK_B_FOURSTEP_LEADING_HGRAD.txt','w')as f:
 print(len(D),file=f)
 for (k,t),c in D.items():print(k,len(t),*(t if t else (0,0)),mp.nstr(c,45),mp.nstr(E[k,t],45),file=f)
# Physical gradient directional derivative fixture for reality-preserving perturbations
rng=np.random.default_rng(98173);x=realvec(rng.normal(size=(1,123)))[0]*np.sqrt(v);u=realvec(rng.normal(size=(1,123)))[0]
def ev(x):return sum(complex(c)*np.prod(x[list(t)])for t,c in R.items()).real
g=np.zeros(123,complex)
for(k,t),c in D.items():g[k]+=complex(c)*np.prod(x[list(t)])
eps=1e-5;er=abs((ev(x+eps*u)-ev(x-eps*u))/(2*eps)-np.vdot(g,u).real)
assert er<1e-7,er
print('gradient fixture',er,'terms',len(D))
