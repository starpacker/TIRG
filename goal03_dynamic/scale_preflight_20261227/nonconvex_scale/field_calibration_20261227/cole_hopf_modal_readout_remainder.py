"""Exact Gaussian Hermite/convolution upper for finite-g modal forward
Cole–Hopf readout remainder, then rigorous passive Gibbs D2 transfer.
No physical samples. Applies to even passive and certified reference only."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import lcm,sqrt,nextafter,inf,factorial
from mpmath import iv
import json
from pathlib import Path
iv.dps=45;I=iv.mpf
def q(x):return I(F(x).numerator)/F(x).denominator
def up(x):return nextafter(float(x.b),inf)
def lo(x):return nextafter(float(x.a),-inf)
m=F(6547816333015511,2251799813685248);P=Path(__file__).parent
d={3:I('1.199824802009'),4:I('1.121298128348'),5:I('1.205727436382')}
def init(R):
 W=[w for w in product(range(-R,R+1),repeat=3)if sum(i*i for i in w)<=R*R];K=[9*sum(i*i for i in w)for w in W]
 s=[1/(F(k)+m)for k in K];S=sum(s);D=lcm(*(v.denominator for v in s));f={k:int(v*D)for k,v in zip(W,s)};f2=defaultdict(int)
 for p,v in f.items():
  for z,c in f.items():f2[(p[0]+z[0],p[1]+z[1],p[2]+z[2])]+=v*c
 return W,S,D,f,f2
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def run(R):
 W,S,D,f,f2=init(R);g=F(float(.02*sqrt(3/R)));g2=q(g*g);s=q(S);c=iv.exp(g2*s/2);zz=3*g2*s;assert zz.b<1
 rows=[]
 for k in ((1,0,0),(1,1,0),(1,2,0)):
  cc1=F(f[k],D);cc2=F(f2[k],D**2);cc3=F(sum(v*f2.get(sub(k,p),0)for p,v in f.items()),D**3);cc4=F(sum(v*f2.get(sub(k,p),0)for p,v in f2.items()),D**4)
  # forward Y_k - X_k -g/2 (φ²)_k (nonzero k).
  part=[3*(c-1)**2*q(cc1),9*(q(g)/2)**2*(c-1)**2*2*q(cc2),27*c*c*q(g)**4*q(cc3)/6,81*c*c*q(g)**6*q(cc4)/24]
  # convolution sup bound ||s*s||∞=sum s² (attained at k=0); n>=5 convolve remaining positive S.
  sup=q(F(f2[(0,0,0)],D**2))
  tail=c*c*sup/(g2*s*s)*(zz**5/120)/(1-zz/6)
  l4=iv.sqrt(sum(part)+tail);mu=iv.sqrt(d[R])*l4
  lead=abs(q(g))/2*iv.sqrt(2*q(cc2));lin=iv.sqrt(q(cc1))
  rows.append(dict(R=R,k=k,Gaussian_linear_L2=up(lin),Gaussian_leading_energy_L2=up(lead),Gaussian_remainder_L4_upper=up(l4),actual_even_passive_remainder_L2_upper=up(mu),ratio_to_Gaussian_leading_energy_upper=up(mu/lead),chaos_L4_squared_upper=[up(a)for a in part],tail_upper=up(tail)));print(rows[-1],flush=True)
 return rows
rows=[]
for R in (3,4,5):rows.extend(run(R))
(P/'COLE_HOPF_MODAL_READOUT_REMAINDER.json').write_text(json.dumps(dict(scope='finite-g exact modal exp Hermite upper and true even passive D2 transfer at actual calibrated R3–5; no active law or inverse RG match',rows=rows),indent=2)+'\n')
