"""Finite conservative mass tilt comparison, original physical box, no new acquisitions."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial as fac,isqrt
from itertools import product
import json
here=Path(__file__).resolve().parent
U=10**32
def sq(x):
 n=isqrt(x*U*U//1);return F(n+(n*n<x*U*U),U)
def ceil(x):return -(-x.numerator//x.denominator)
def root4(x):return sq(sq(x))
def exlo(x,N=240):return sum(x**k/F(fac(k))for k in range(N+1))
def exhi(x,N=120):return exlo(x,N)+x**(N+1)/fac(N+1)/(1-x/F(N+2))
elow=exlo(F(1),40)
def up(x):return str(F(ceil(x*10**24),10**24))
q0=F('2.974');b=F('.824');K=[9*sum(i*i for i in z)for z in product(range(-3,4),repeat=3)if sum(i*i for i in z)<=9]
sig=F('.4251917227372341');Z2=1+sig*sig
def mgf(t):
 q=[q0+k for k in K];a=[1-2*t/z for z in q];assert min(a)>0
 den=__import__('functools').reduce(lambda x,y:x*y,a,F(1))
 M=sq(1/den)*exhi(b*b*t/a[K.index(0)])
 v=[1/(z-2*t)for z in q];a0=1-2*t/q0
 mean=sum(v)+b*b/a0**2
 var=2*sum(z*z for z in v)+4*b*b/q0/a0**3
 return M,M*(mean*mean+var)
data=[(F(t,10),mgf(F(t,10)))for t in range(5,15)]
def tail(R):
 dx=min(root4(Z2*m2/exlo(t*R*R))for t,(M,m2)in data)
 dA=min(root4(Z2*M*(F(2)/(elow*t))**4/exlo(t*R*R))for t,(M,m2)in data)
 return dx,dA
fm=json.load(open(here.parent/'mass_score_response/form_moments.json'))
F4=F(fm['form']['true_L4']);DF4=F(fm['derivative']['true_L4']);FX=F(fm['action']['true_L2'])
R0=F('.006555103724023863318')
V0=F(json.load(open(here.parent/'direct_kl_bridge/price_bridge_rank6.json'))['U_L4'])+root4(F('.000287456893213827173673720'))
r2=sq(F(1,2))
def w(c):return V0*F4/(4*c)+R0+c*r2*R0+r2*DF4*F4/c
# deterministic optimization on frozen proof grid; all retained selected values rigorous arithmetic.
RG=[(F(r,10),*tail(F(r,10)))for r in range(40,66)]
CG=[(F(j,10),w(F(j,10)))for j in range(30,81)]
# log Harnack comparison (dimensionless t) coupling coefficient.
C0,s=min((sq(s)/2+sq(1/(2*(exlo(2*s)-1))),s)for s in [F(j,20)for j in range(15,41)])
rows=[]
for delta in map(F,['.001','.005','.01','.025','.05','.1']):
 alpha=1+delta
 best=None;endbest=None
 for R,dx,dA in RG:
  ex=exhi(delta*R*R/4)
  for c,wr in CG:
   residual=delta*ex*(dx+FX+(R*R/4)*ex*wr)
   Href=C0*residual*sq(1/alpha)
   Htilt=delta*ex*dA
   H=Href+Htilt
   row=(H,R,c,residual,Href,Htilt,dx,dA)
   if best is None or row<best:best=row
   end=(sq(F('.016'))*residual+2*Htilt,R,c,residual,Htilt)
   if endbest is None or end<endbest:endbest=end
 H,R,c,residual,Href,Htilt,dx,dA=best
 end,Rend,cend,rend,tend=endbest
 rows.append(dict(endpoint_sqrt_density_difference_L2=up(end),endpoint_per_delta=up(end/delta),endpoint_R=str(Rend),endpoint_cap=str(cend),endpoint_residual=up(rend),endpoint_ideal_tail_H=up(tend),delta=str(delta),R=str(R),cap=str(c),residual_L2=up(residual),H_stationary_to_bounded_tilt=up(Href),H_bounded_to_ideal=up(Htilt),H_total=up(H),H_per_delta=up(H/delta),H_full_prep_equal_path=up(H),display=float(H)))
out=dict(scope='finite original-box positive conservative mass perturbation; exact time-even reweight with true stationary preparation Hellinger bound via contractive path comparison, not camera score or ξ',logharnack_s=str(s),dimensionless_H_coefficient=up(C0),rows=rows)
print(json.dumps(out,indent=2));(here/'finite_price.json').write_text(json.dumps(out,indent=2)+'\n')
