"""True even passive L2 lower of Gaussian-normal quadratic readout and
upper higher even Hermites via exact cycle moments, no active law or RG."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from mpmath import iv
from math import nextafter,inf,sqrt,lcm
from pathlib import Path
import json
iv.dps=45;I=iv.mpf
def q(x):return I(F(x).numerator)/F(x).denominator
def up(x):return nextafter(float(x.b),inf)
def lo(x):return nextafter(float(x.a),-inf)
D2={3:I('1.199824802009'),4:I('1.121298128348'),5:I('1.205727436382')};m=F(6547816333015511,2251799813685248)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
rows=[]
for R in (3,4,5):
 W=[k for k in product(range(-R,R+1),repeat=3)if sum(i*i for i in k)<=R*R];s={k:1/(9*sum(i*i for i in k)+m)for k in W};S=sum(s.values());cv=iv.sqrt(D2[R]**2-1);g=F(float(.02*sqrt(3/R)));g2=q(g*g);zz=3*g2*q(S)
 for k in ((1,0,0),(1,1,0),(1,2,0)):
  v=2*sum(sp*s.get(sub(k,p),F(0))for p,sp in s.items())
  alt=sum(sp**2*s.get(add(p,k),F(0))**2 for p,sp in s.items())
  block=sum(sp*s.get(add(p,k),F(0))**2*s.get(add(add(p,k),k),F(0))for p,sp in s.items())
  var=v*v+16*(alt+2*block) # Wick graph degree2 four vertices, disconnected+connected cycles
  lower=q(v)-cv*iv.sqrt(q(var));upper=q(v)+cv*iv.sqrt(q(var))
  # even part of e^{-g²S/2}Y_k after subtracting its leading gaussian-normal g/2 φ²:
  # n>=4 even. hypercontractive L4² ≤ sup(s*s)*g^-2 S^-2 Σ_{n>=4} z^n/n!. 
  # sharpen n4 exact convolution shell grouping if needed; tail bound includes odd n conservatively.
  sup=q(sum(x*x for x in s.values()));tail=sup/(g2*q(S)**2)*(zz**4/24)/(1-zz/5)
  residual=iv.sqrt(D2[R]*tail)
  lead=abs(q(g))/2*iv.sqrt(max(I(0).a,lower.a))
  row=dict(R=R,k=k,Gaussian_quad_L2_sq=float(v),Gaussian_quad_square_variance=float(var),true_even_passive_quad_L2_sq_interval=[max(0.,lo(lower)),up(upper)],higher_even_L2_upper=up(residual),leading_even_L2_lower=lo(lead),ratio_higher_to_leading_upper=up(residual/lead) if lead.a>0 else None);rows.append(row);print(row,flush=True)
Path('COLE_HOPF_EVEN_ENERGY_PROJECTION.json').write_text(json.dumps(dict(scope='exact even passive mode energy leading term lower via four-Wick-cycle covariance transfer; upper all higher even readout terms. No RG/active claim',rows=rows),indent=2)+'\n')
