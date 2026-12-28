"""Rigorous bounded odd full-gradient anchor density comparison. The
cutoff-induced Hodge residual remains separately paid; no simulations."""
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
from math import nextafter,inf
import json
I=iv.mpf;iv.dps=50;P=Path(__file__).parent
def q(x):return I(F(x).numerator)/F(x).denominator
def up(x):return nextafter(float(x.b),inf)
j=json.loads((P/'fn_field_finite_drive/ANCHOR_GRADIENT.json').read_text());chi2=I(str(nextafter(j['true_passive_chi_L2_upper_by_p']['4'],inf)))**2
D={2:I('1.205727436382'),4:I('1.532160859907'),6:I('1.995267486160'),8:I('2.778613830253')}
# Smooth odd saturation: φ'=1 on |χ|<=M, derivative1−3t²+2t³ in transition Δ,
# derivative0 outside, bound M+Δ/2; μ even and χ odd => Zε≥1, uniform ε.
def cm1(x):return (iv.exp(x)+iv.exp(-x))/2-1
def gd(p,L):
 return iv.exp(iv.ln(1+cm1(q(p*L))/q(L*L)*chi2)/q(p))
rows=[]
for M in (F(3,4),F(1),F(3,2),F(2)):
 delta=F(1,4);L=M+delta/2;ds={str(p):up(gd(F(p),L))for p in (2,3,4,6,8)}
 out={}
 for p in (2,3,4,6):
  opts=[]
  for s in D:
   if s<=p:continue
   r=F(s-1,p-1);v=r/(r-1)
   bound=gd(p*v,L)*iv.exp(iv.ln(D[s])*q(F(s)/(r*p)))
   opts.append((up(bound),s,str(p*v)))
  out[str(p)]=dict(best=min(opts)[0],options=opts)
 rows.append(dict(M=str(M),delta=str(delta),absolute_clip_bound=str(L),rho_clip_over_even_Lp_upper=ds,rho_clip_over_gaussian_Lp_upper=out))
 print(rows[-1],flush=True)
(P/'R5_BOUNDED_ANCHOR_COMPARATOR.json').write_text(json.dumps(dict(scope='uniform |epsilon|<=1 bounded odd full chi_G anchor density only; true active and tail source not included',chi_passive_L2_square_upper=up(chi2),rows=rows),indent=2)+'\n')
