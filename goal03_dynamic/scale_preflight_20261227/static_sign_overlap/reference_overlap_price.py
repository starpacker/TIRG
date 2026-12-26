"""Strongly-convex reference triangle for actual centered ± stationary sign posterior."""
import json
from pathlib import Path
from fractions import Fraction as F
from math import factorial as fac,isqrt
from itertools import product
here=Path(__file__).resolve().parent
U=10**30
def sq(x):
 y=isqrt(x*U*U//1);return F(y+(y*y<x*U*U),U)
def up(x):
 return str(F(-(-x*10**24//1),10**24))
def exlo(x,N=220):return sum(x**n/fac(n)for n in range(N+1))
def exhi(x,N=220):
 assert x<N+2
 return exlo(x,N)+x**(N+1)/fac(N+1)/(1-x/F(N+2))
elow=exlo(F(1),40)
q0=F('2.974');b=F('.824');R=F('3.5')
K=[9*sum(i*i for i in z)for z in product(range(-3,4),repeat=3)if sum(i*i for i in z)<=9]
def mgf(t):
 a=[1-2*t*(F(1,40)if k==0 else 1)/(q0+k)for k in K]
 assert min(a)>0
 den=F(1)
 for h in a:den*=h
 return sq(1/den)*exhi(t*b*b/(40*a[K.index(0)]))
# phi_odd ≤ (10.25*b/40)|Y0| (s_max−R)_+
# |Y0|≤sqrt40*s_max+b and union upper over ±s.
def radial(t):
 m=mgf(t);v=2*t*R-4/R
 assert v>0
 coef=(F('10.25')*b/40)**4*(sq(F(40))+b/R)**4
 gamma4=2*coef*R**4/exlo(t*R*R)*(4/(elow*v))**4*m
 # nu3 density L2²≤1.156698...
 return sq(sq(F('1.156698114261')*gamma4)),gamma4
r,t,g4=min((radial(F(i,100))[0],F(i,100),radial(F(i,100))[1])for i in [350,400,450,500,525,550,575,585])
odd=F(json.load(open(here/'reference_odd.json'))['nu3_L2'])+r
Jref=odd*odd
D=F('.000122430')
# J=1/2 triangular discrimination: exact Hilbert embedding p exp(-tp) so sqrtJ is distance.
# J<=H^2<=KL. nu± J=E_m tanh²(phi_odd)<=E_m phi_odd².
Jphys=(2*sq(D)+odd)**2
Jpath=Jphys+F('.024216085512361')
out=dict(scope='original centered ±g stationary sign-posterior using verified nu3 and true stationary entropy; no camera time arrow KL change',nu3_odd_poly_L2=json.load(open(here/'reference_odd.json'))['nu3_L2'],radial_odd_L2=up(r),tilt=str(t),radial_gamma4=up(g4),reference_J_upper=up(Jref),true_static_J_upper=up(Jphys),true_forward_path_sign_posterior_second_upper=up(Jpath),old_static_projected=json.load(open(here/'price.json'))['static_sign_posterior_second'],true_mu_nu3_KL_upper=str(D))
print(json.dumps(out,indent=2));(here/'reference_overlap_price.json').write_text(json.dumps(out,indent=2)+'\n')
