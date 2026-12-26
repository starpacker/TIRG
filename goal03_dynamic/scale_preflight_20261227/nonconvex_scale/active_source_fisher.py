"""Exact rational finite-model lower on active uniform source from stationary Fisher.
No Hartree or numerical invariant law. Finite cutoff, prescribed growth path."""
from fractions import Fraction as F
from math import isqrt
from itertools import product
import json
from pathlib import Path
S=10**12
def sqrtlo(a):
 a=F(a);assert a>=0;return F(isqrt((a.numerator*S*S)//a.denominator),S)
def sqrthi(a):return sqrtlo(a)+F(1,S)
def run(R,r):
 k=F(R,3);u=k;g2=F(1,2500)/k;glo=sqrtlo(g2)
 K=[9*sum(x*x for x in n)for n in product(range(-R,R+1),repeat=3)if sum(x*x for x in n)<=R*R]
 N=len(K);a=max(F(0),-r);cr=u/6-g2*max(K)/8;assert cr>0
 def boundV(p):return (a+sqrthi(a*a+4*cr*(N+2*(p-1))))/(2*cr)
 # ||X||_{2(p+1)}^2 ≤ boundV(p); EV ≤ boundV(1) and EV³ ≤ boundV(2)^3.
 V=boundV(1);V3=boundV(2)**3
 fisher=sum(K)+N*(r+u*V/2)
 S1=sum(sqrtlo(j)for j in K);G=S1*S1/fisher;source=glo*G
 # exact odd F=r X0+u/6 ∫X³ = gG in mean
 # quartic moment identity with L4 Bernstein instead of crude pointwise sup
 A=(N+a*V)/cr
 A32=12/u*((a+3*g2/u*(27*R*R)**2)*A+3*N*V)
 EF2=(abs(r)*sqrthi(V)+u/6*sqrthi(A32))**2
 tv=source**2/EF2
 return dict(R=R,N=N,rprime=str(r),u=str(u),g2=str(g2),radial_c=str(cr),V_upper=float(V),Fisher_upper=float(fisher),G_lower=float(G),G_per_mode_lower=float(G/N),source_lower=float(source),TV_sign_lower=float(tv),A_upper=float(A),A32_upper=float(A32),G_exact=str(G),source_exact=str(source),TV_exact=str(tv))
rows=[run(3,F(1)),run(4,F(-5,4)),run(4,F(-5,2)),run(5,F(-9,4)),run(6,F(-9,2))]
Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2)+'\n');print(json.dumps([{k:v for k,v in row.items()if not k.endswith('_exact')}for row in rows],indent=2))

# Asymptotic, uniform over |rprime|/R²≤1/4, using exact lattice Riemann-sum limits
pl=F('3.14159265358979');pu=F('3.14159265358980')
Ncoef=4*pu/3;Kcoef=36*pu/5;sumcoef=3*pl
c=F(1,18)-F(27,20000);a=F(1,4)
Vcoef=(a+sqrthi(a*a+4*c*Ncoef))/(2*c)
Icoef=Kcoef+Ncoef*(a+Vcoef/6)
Gcoef=sumcoef**2/Icoef;sourcecoef=sqrtlo(F(3,2500))*Gcoef
Acoef=(Ncoef+a*Vcoef)/c
A32coef=36*((a+F(19683,2500))*Acoef+3*Ncoef*Vcoef)
F2coef=(a*sqrthi(Vcoef)+sqrthi(A32coef)/18)**2
TV=sourcecoef**2/F2coef
asy=dict(scope='uniform asymptotic rprime/R² bounded by 1/4, no uniform source h; full-field sign total variation not low-mode critical symmetry',V_per_R_limupper=float(Vcoef),G_per_R3_liminf=float(Gcoef),source_per_R2p5_liminf=float(sourcecoef),A_per_R2_limupper=float(Acoef),A32_per_R3_limupper=float(A32coef),TV_sign_liminf=float(TV),TV_exact_lower=str(TV),source_exact_lower=str(sourcecoef))
Path(__file__).with_name('active_source_fisher_asymptotic.json').write_text(json.dumps(asy,indent=2)+'\n')
print(json.dumps({k:v for k,v in asy.items()if 'exact'not in k},indent=2))
