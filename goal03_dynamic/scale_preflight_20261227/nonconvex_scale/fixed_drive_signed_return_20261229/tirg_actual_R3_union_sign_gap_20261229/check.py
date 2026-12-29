"""Original R3 archived comparison moments only. No physical acquisition."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
import json, hashlib
here=Path(__file__).resolve().parent
raw=here/'raw'
def read(n):return json.loads((raw/n).read_bytes())
def rt(x):
 assert x>=0
 z=x*10**72
 a=isqrt(z.numerator//z.denominator)
 return F(a+int(a*a<z),10**36)
def up(x,n=18):
 z=x*10**n; a=-((-z.numerator)//z.denominator)
 return str(a//10**n)+'.'+str(a%10**n).zfill(n)
K=lambda k:9*sum(x*x for x in k)
m=[k for k in product(range(-3,4),repeat=3)if K(k)<=81]
qg={k:F('2.974')+K(k) for k in m};sub=lambda k,p:tuple(a-b for a,b in zip(k,p))
e=F('1.974')-(F('.824')**2+sum(1/x for x in qg.values()))/2
def value(k):
 ans=e*e/qg[k]
 for x in m:
  y=sub(k,x)
  if y in qg:ans+=2*(F(K(x)+K(y)-K(k),100)-F('.412'))**2/(qg[x]*qg[y])
  for u in m:
   r=sub(y,u)
   if r in qg:ans+=1/(6*qg[x]*qg[u]*qg[r])
 return ans
a,b,c,d=(1,0,0),(1,1,0),(1,2,0),(2,1,0)
means=[value(k) for k in (a,b,c,d)]
assert means[2]==means[3]
q1,q2,q3=qg[a],qg[b],qg[c]
Q=q1+q2+q3
gapA=2*q1+q2+2*q3
assert 3*q3>gapA
# k A charge, l B charge; neutral i=k-l,j=-2k-l, l odd.
for k,l in product(range(-10,11),repeat=2):
 if l%2==0:continue
 wt=abs(k-l)*q1+abs(-2*k-l)*q2+(abs(k)+abs(l))*q3
 assert wt>=Q
 if k:assert wt>=gapA
assert Q+2*q3>gapA
sigma=F(read('mass_checked.json')['sigma'])
joint=read('joint.json')
mom=read('moments.json')['1']['c']
muB=sum(means[j] for j in (0,1,3))
varB=F(joint['B']['plus']['half_squared_fourth_upper'])-muB**2
varC=F(mom['v4'])-means[2]**2
assert varB>0 and varC>0
# True original stationary density comparison; union includes one extra c shell.
D_B=2*(muB+sigma*rt(varB))
D_C=2*(means[2]+sigma*rt(varC))
D_union=D_B+D_C
# Identical original low film sample times and detector; four-mode union is a proof auxiliary.
T=F('0.016')
pB=(1/Q+T/2)*D_B
pUnion=(1/Q+T/2)*D_union
pUnion_initial=D_union/Q
odd_A_var=D_union/(4*gapA)
od_A_only_bound=8*odd_A_var # only if even conditional shape term is zero (not presumed).
# Full union sign norm pU^2, frozen R3 prior B lower from cited archive line.
pB_lower=F('0.000086962963275196')
delta_upper=pUnion-pB_lower
out={"scope":"conditional true original R3; inherited original Gaussian density comparison. No new trajectories or confirmation access.",
"gamma_drift_half_squared_per_leg":[up(x) for x in means],
"union_odd_gap":up(Q),"union_odd_A_content_gap":up(gapA),
"gamma_variance_ZB_upper":up(varB),"gamma_variance_ZC_upper":up(varC),
"mu_real_B_drift_squared_upper":up(D_B),"mu_real_extra_C_drift_squared_upper":up(D_C),"mu_real_union_drift_squared_upper":up(D_union),
"pB_squared_upper_reproduced":up(pB),"pUnion_initial_squared_upper":up(pUnion_initial),"pUnion_fiveframe_squared_upper":up(pUnion),
"pB_lower_inherited":str(pB_lower),"sign_synergy_delta_upper":up(delta_upper),
"odd_A_Hermite_variance_upper":up(odd_A_var),
"conditional_static_synergy_odd_only_if_even_shape_zero_NOT_FULL_BOUND":up(od_A_only_bound),
"sha256_inputs":{n:hashlib.sha256((raw/n).read_bytes()).hexdigest() for n in ('mass_checked.json','joint.json','moments.json')}}
if __name__=='__main__':print(json.dumps(out,indent=2))
