"""Explicit uniform (coarse) χ3/χ2 derivative constants; no physical samples."""
from fractions import Fraction as F
from itertools import product
from math import nextafter,inf
from mpmath import iv
from pathlib import Path
import json
iv.dps=80
P=Path(__file__).parent
I=lambda a:iv.mpf(a.numerator)/a.denominator if isinstance(a,F)else iv.mpf(str(a))
U=lambda x:nextafter(float(x.b),inf)
m=F(6547816333015511,2251799813685248);u=F(float(5/3));g=F(8930491573653433,576460752303423488)
W=[q for q in product(range(-5,6),repeat=3)if sum(x*x for x in q)<=25];N=len(W);Ks=[9*sum(x*x for x in q)for q in W]
# beta bilinear bound: ∥P∇φ·∇ψ∥₂≤sqrt(ΣK *Kmax)∥φ∥₂∥ψ∥₂.
B=I(g)*iv.sqrt(I(sum(Ks)*max(Ks)));C=I(u*N/6);a=I(u/3)
# χ3 grad/hess may use contraction without tiny c_R.
C1=5*B*C/a
C2=40*B*C/a+60*B*C*C/(a*a)
# exact product Mahler bound c_R≥2^-120; variational flow J ratio prefactor ≤2.
c=I(F(1,2**120));gamma=3*c/(2*N)
H=12*C/(a*(I('.5')-gamma));J3=12*C*(1+3*H)/(a*(1-2*gamma))
C3=B*C*(60+60*H+5*J3)/(3*gamma*a)
# f2=||gradχ3||²−β2·gradχ3, degree4.
f20=C1*(C1+B)
f21=2*C1*C2+2*B*C1+B*C2
f22=2*C2*C2+2*C1*C3+2*B*C1+4*B*C2+B*C3
A2=f20/a;G2=2*f21/a;H2=(f22+f21*H)/(2*gamma*a)
# outside radius S, |χ2|≤A2 R². Want ≤.1 Q≥u R⁴/240.
S=iv.sqrt(240*A2/I(u))
out=dict(scope='coarse directed global homogeneous χ3/χ2 derivative majorants, not useful small actual density contraction',N=N,beta_bilinear=B.b.__str__(),B=U(B),gradU4_C=U(C),chi3_grad_C=U(C1),chi3_hess_C=U(C2),chi3_third_C=U(C3),gamma_lower=float(gamma.a),chi2_value_C=U(A2),chi2_grad_C=U(G2),chi2_hess_C=U(H2),splice_radius_for_chi2_le_0p1_Q=U(S),f2_C0=U(f20),f2_C1=U(f21),f2_C2=U(f22))
(P/'CHI2_BOUNDS.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
