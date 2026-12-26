"""Original fixed-box rigorous stationary mass response price, conditional on existing true density/hodge certificates."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
from math import factorial as fac,comb,isqrt
from itertools import product
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'mass_tangent_development'))
# reuse only functions from previous proof (file includes output at import, harmless)
from burn_bound import moment,root,exp_upper,ceil,K,ga,sigma,U,elow
q0=F('2.974');b=F('.824');Z2=1+sigma*sigma
def exp_lower(x,N=300):return sum(x**k/fac(k)for k in range(N+1))
def tail(R,t):
 # E_mu |X|² 1_{|X|>R}, use Cauchy then Gaussian tilted ∥X∥² mgf derivative.
 q=[q0+k for k in K]
 a=[1-2*t/z for z in q];assert min(a)>0
 den=__import__('functools').reduce(lambda x,y:x*y,a,F(1))
 mg= root(1/den,2)*exp_upper(b*b*t/a[K.index(0)])
 v=[1/(z-2*t)for z in q];a0=1-2*t/q0
 mean=sum(v)+b*b/a0**2
 var=2*sum(z*z for z in v)+4*b*b/q0/a0**3
 return root(Z2*mg*(mean*mean+var)/exp_lower(t*R*R),4)
def potential_tail(R,t):
 q=[q0+k for k in K]
 a=[1-2*t/z for z in q]
 den=__import__('functools').reduce(lambda x,y:x*y,a,F(1))
 mg=root(1/den,2)*exp_upper(b*b*t/a[K.index(0)])
 # sup_{s>=R²} (s-R²)^4 exp(-t(s-R²))=(4/(et))^4
 return root(Z2*mg*(F(2)/(elow*t))**4/exp_lower(t*R*R),4)
m1,m2,m3,m4=ga[1:5]
var=(m2-m1*m1)/4;cent4=(m4-4*m1*m3+6*m1*m1*m2-3*m1**4)/16
A_sd=root(var+sigma*root(cent4-var*var,2),2)
M2=root(Z2*m2,4)
f=json.load(open('form_moments.json'));F4=F(f['form']['true_L4']);DF4=F(f['derivative']['true_L4']);FX=F(f['action']['true_L2'])
R0=F('.006555103724023863318')
vprice=json.load(open(here.parent/'direct_kl_bridge/price_bridge_rank6.json'))
P4=root(F('.000287456893213827173673720'),4)
V0_4=F(vprice['U_L4'])+P4
# cap form χ=min(1,c/||F||_F), norm w_c:
# (1−χ)V0 + χR0−s+χ i_s F+ (∇χ)⌟F. Use skew operator≤Frob/√2.
r2=root(F(1,2),2)
def w(c):
 return V0_4*F4/(4*c)+R0+c*r2*R0+r2*DF4*F4/c
best=None;rows=[]
for R10 in range(35,81):
 R=F(R10,10)
 z=min(tail(R,F(t,10))for t in range(5,15))
 for ci in range(10,101):
  c=F(ci,10);e=w(c)
  k=2*z+FX+R*R*e/4
  h=A_sd+k
  rec=(h,k,R,c,z,e)
  if best is None or rec<best:best=rec
h,k,R,c,z,e=best
# compare actual stationary path Fisher (mass score): E h²+T E∫X²/(2T).
T=F('.016')
# For clipped response k_R with H^-1 forcing norm B_R:
# E|k_R(X_T)-k_R(X0)|² <= 2T B_R²; pay discarded A-A_R endpoint norm separately.
epbest=None
for R10 in range(35,91):
 R1=F(R10,10)
 zg=min(tail(R1,F(t,10))for t in range(5,15))
 za=min(potential_tail(R1,F(t,10))for t in range(5,15))
 for ci in range(10,101):
  c1=F(ci,10);e1=w(c1)
  BR=zg+FX+R1*R1*e1/4
  ee=root(2*T,2)*BR+2*za
  rec=(ee,R1,c1,BR,za)
  if epbest is None or rec<epbest:epbest=rec
ee,R1,c1,BR,za=epbest
J=h*h+T*M2*M2/2;old=M2*M2*(1+T/2)
def fmt(x,n=24):return str(F(ceil(x*10**n),10**n))
out=dict(scope='actual original stationary mass sensitivity at ρ=0; clipped antisymmetric form energy and exact Gaussian moments; not a scale or KL derivative estimate',R=str(R),form_cap=str(c),mass_gradient_tail=fmt(z),current_residual_L2=fmt(e),explicit_radial_action_L2=fmt(FX),mass_potential_sd=fmt(A_sd),response_correction_gradient_L2=fmt(k),mass_stationary_score_L2=fmt(h),generic_stationary_score_L2=fmt(M2),physical_path_fisher=fmt(J),generic_path_fisher=fmt(old),endpoint_log_ratio_derivative_L2=fmt(ee),endpoint_R=str(R1),endpoint_form_cap=str(c1),endpoint_Hminus1_force=fmt(BR),endpoint_potential_tail=fmt(za),endpoint_old_L2=fmt(2*k),factor=float(old/J),display=dict(R=float(R),c=float(c),grad_k=float(k),score=float(h),path_fisher=float(J),old=float(old),endpoint_log_ratio_derivative=float(ee)))
print(json.dumps(out,indent=2));(here/'response_price.json').write_text(json.dumps(out,indent=2)+'\n')
