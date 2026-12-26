"""Numerical pricing of exact nuisance-translation and sign posterior identity (original box)."""
from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path
here=Path(__file__).resolve().parent
from math import factorial as fac
U=10**30
def sq(x):
 n=isqrt(x*U*U//1);return F(n+(n*n<x*U*U),U)
def exp_upper(x,N=100):
 s=sum(x**k/F(fac(k))for k in range(N+1))
 z=s+x**(N+1)/fac(N+1)/(1-x/F(N+2));return F(-(-z*U//1),U)
def up(x,n=24):
 m=-(-x*10**n//1);return str(F(m,10**n))
p=json.load(open(here.parent/'mass_score_response/response_price.json'));m=json.load(open('gauge_moments.json'));op=json.load(open('odd_mass_polynomials.json'))
R=F('.006555103724023863318');A=F(p['mass_potential_sd']);K=F(p['response_correction_gradient_L2'])
S0=F(m['score']['true_L2'])+R
rad=F(m['residual']['true_L2'])+R
sig=F('.4251917227372341');ml=F('.824')-sig*sq(1/F('2.974'))
T=F('.016')
rows=[]
for row in m['drift']:
 c=F(row['cprime']);d=F(row['L2']);h=min(sq(max(F(),A*A+2*c*ml+c*c*S0*S0))+K,sq(F(p['mass_stationary_score_L2'])**2+2*c*(ml-K)+c*c*S0*S0))
 score=h*h+T*d*d/2
 rows.append(dict(c=str(c),h=up(h),path_fisher=up(score),display=float(score)))
best=min(rows,key=lambda x:F(x['path_fisher']))
c=F(op['cprime']);gauge=next(x for x in rows if F(x['c'])==c)
# full single-sign path signed coordinate J=E_m x² <= I/2.
f=json.load(open('/tmp/tirg-active/goal03_dynamic/density_prefix/flux.json'))
U2=sq(F(f['mean'])+sig*sq(F(f['var'])))
PS4=sq(sq(F('.000287456893213827173673720')))
V=U2+PS4+R
J=T*V*V/2
# time-even sign-odd polynomial score and centered radial correction.
E2=F(op['A_odd']['true_L2'])+T/2*F(op['source_odd']['true_L2'])
E4=F(op['A_odd']['true_L4'])+T/2*F(op['source_odd']['true_L4'])
shift4=abs(c)*F(m['residual']['true_L4'])
# Var_lambda(x_sigma) <= (E_lambda x_sigma²); its mean <= J and 0<=W<=1.
# covariance sign-odd E_o and shift polynomial bound by (E W²)^1/4 * L4.
poly=sq(sq(J))*(E4+shift4)
# k with H1 bound: Ent(k²)<=2K², mu k²<=K². For W∈[0,1] with mean <=J, entropy bound.
# avoid log numerical certification via log(1+x) <= x; stronger exact rational use atanh series.
def logupper(x):
 x=F(-(-x*U//1),U)
 assert x>=1
 # x in [1,..]; range reduction
 j=0
 while x>2:x/=2;j+=1
 def l(z):
  t=(z-1)/(z+1)
  return sum(2*t**(2*k+1)/F(2*k+1)for k in range(40))+2*t**81/(81*(1-t*t))
 return l(x)+j*l(F(2))
opt=min(( (2*K*K+K*K*logupper(1+J*(exp_upper(F(l,10))-1)))/F(l,10),F(l,10)) for l in range(1,121))
kcost=sq(opt[0]);s_cost=abs(c)*R
endpoint=F(p['endpoint_log_ratio_derivative_L2'])+2*abs(c)*rad
out=dict(scope='actual original-box local mass nuisance translation, upper on shifted latent path Fisher and conservative sign-mix signed derivative; not camera projection or ξ',zero_mean_lower=str(F(ml*10**24//1,10**24)),zero_score_L2=up(S0),radial_shift_response_centered_L2=up(rad),best=best,gauge=gauge,prior_path_fisher=p['physical_path_fisher'],gauge_endpoint_logratio_derivative=up(endpoint),full_single_sign_J_upper=up(J),odd_time_even_poly_L2=up(E2),odd_time_even_poly_L4=up(E4),sign_covariance_poly_fee=up(poly),sign_covariance_H1_fee=up(kcost),entropy_lambda=str(opt[1]),unknown_shift_s_fee=up(s_cost),generic_sign_mixture_xprime_L2=up(endpoint+poly+kcost+s_cost),rows=rows)
(here/'gauge_price.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
