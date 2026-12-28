"""Exact global conditional-zero active-mean anchor, actual binary R5.
No new data, no H-only tilted physics. Conditional Brascamp–Lieb, covariance
Cramér inequality, and coercive quartic virial furnish Ψ' and Ψ bounds."""
from fractions import Fraction as F
from mpmath import iv
from math import nextafter,inf
from collections import Counter
from itertools import product
import json
from pathlib import Path
iv.dps=45;I=iv.mpf
def q(x):return I(F(x).numerator)/F(x).denominator
def up(x):return nextafter(float(x.b),inf)
def lo(x):return nextafter(float(x.a),-inf)
K=[9*sum(z*z for z in w)for w in product(range(-5,6),repeat=3)if 0<sum(z*z for z in w)<=25];C=Counter(K);N=len(K)
r=F(-4462154872427011,2251799813685248);u=F(7505999378950827,4503599627370496);H=F(float(-7.704731877169397));a=F(6547816333015511,2251799813685248);g=F(Path('fn_field_R5_primal/A_MIX_ROOT0.txt').read_text().splitlines()[0]);S_r=sum(1/(F(k)+r)for k in K);B=u/2
A={k:F(k)+r+u*S_r/2 for k in C};assert min(A.values())>0
upper_derivative=H+g*(N+6*r*r/u)
# α lower derivative from inverse mean Hess via integration by parts; use directed arctan via atan2
def psi(x):
 low=q(H)*x
 for k,n in C.items():
  low+=q(g*n*k)/iv.sqrt(q(A[k]*B))*iv.atan2(x*iv.sqrt(q(B/A[k])),I(1))
 high=q(upper_derivative)*x
 # For x interval nonnegative, safe absolute upper of Ψ across x
 return low,high
def density(x):
 # upper zero marginal relative to dx via old exact Z lower under ν_a
 z=iv.sqrt(q(a)/(2*iv.pi))/I('1414.740410065675')*iv.exp(-q(r)*x**2/2-q(u)*x**4/24)
 for k,n in C.items():z*= (q(F(k)+a)/(q(F(k)+r)+q(u/6)*x**2))**(I(n)/2)
 return z
def main():
 rows=[];pvals=(1,2,3,4,6,8);obs={p:I(0)for p in pvals}
 for xx in (F(0),F(1,2),F(1),F(3,2),F(2),F(5,2),F(3),F(4),F(5),F(6)):
  l,h=psi(q(xx));dlo=q(H)+q(g)*sum(q(n*k)/(q(A[k])+q(B)*q(xx*xx))for k,n in C.items())
  row=dict(abs_x=float(xx),Psi_positive_x_interval=[lo(l),up(h)],derivative_interval=[lo(dlo),up(q(upper_derivative))]);rows.append(row);print(row,flush=True)
 # central interval Lebesgue upper using true μ0_x bound. For each p moments exact;
 # E exp(p Ψ)=E cosh(p Ψ) by old even μ0; normalizer≥1. 
 step=F(1,250);L=F(8);n=int(L/step)
 for j in range(n):
  x=I([q(j*step).a,q((j+1)*step).b]);l,h=psi(x);v=max(abs(l.a),abs(l.b),abs(h.a),abs(h.b));w=density(x)
  for p in pvals:obs[p]+=2*q(step)*w.b*((iv.exp(I(p)*v)+iv.exp(-I(p)*v))/2).b
 # tail |Ψ|≤max(|H|,|upper_derivative|)|x| by I≥0. Quartic log tangent at L,
 # high determinant factor decreases with |x|. symmetric 2 tails.
 coef=max(abs(H),abs(upper_derivative));det=I(1)
 for k,n0 in C.items():det*=(q(F(k)+a)/q(F(k)+r+u*L*L/6))**(I(n0)/2)
 pre=iv.sqrt(q(a)/(2*iv.pi))/I('1414.740410065675')*det
 for p in pvals:
  slope=-r*L-u*L**3/6+p*coef;assert slope<0 and -r-u*L*L/2<0
  tail=2*pre*iv.exp(q(-r*L*L/2-u*L**4/24+p*coef*L))/q(-slope)
  obs[p]+=tail
 out=dict(scope='global exact binary even-passive conditional active mean anchor Ψ; nonperturbative H cancellation, no active steady comparison or physical simulation',H=str(H),g=str(g),S_r=str(S_r),Psi_prime_upper=up(q(upper_derivative)),rows=rows,reference_over_even_density_Lp_upper={str(p):up(iv.exp(iv.ln(z)/p))for p,z in obs.items()})
 Path('R5_ZERO_ANCHOR_VIRIAL.json').write_text(json.dumps(out,indent=2)+'\n');print(out['reference_over_even_density_Lp_upper'],flush=True)
if __name__=='__main__':main()
