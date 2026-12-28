"""Weak score Cauchy certificate only; finite h, no active drive remainder."""
from pathlib import Path
import sys,json,math,hashlib
from fractions import Fraction as F
from mpmath import iv
P=Path(__file__).resolve().parent;BASE=P.parent;sys.path.insert(0,str(BASE))
from passive_conditional_high_dual_qmc import FieldStrang,PARAM,H
from static_drift_moment_diagnostic import NOISE
iv.dps=60;I=iv.mpf
def ii(x):return I(x.numerator)/x.denominator
def up(x):return math.nextafter(float(x.b),math.inf)
def lo(x):return math.nextafter(float(x.a),-math.inf)
rows=[]
for R in (4,5):
 j=json.load(open(P/f'FINITE_TRIAD_TIGHT_R{R}.json'),parse_float=str);M=FieldStrang(R,PARAM[R][0],0,H).model;m=F(float(M.m[0]));g=F(float(M.g))
 D=I('1.205727436382' if R==5 else '1.121298128348')
 d=I(j['signed_weak_difference_lower']);assert d.a>0
 s=[1/(F(k)+m)for k in (9,18,45)];nu=[F(float(NOISE[k]))for k in (9,18,45)]
 def bound(f):
  M2=D*iv.sqrt(I(720))*ii(math.prod(a+f*b for a,b in zip(s,nu)))
  # conservative score-Cauchy using W=P-P^Theta and E0 W² ≤4 E0 P².
  weak=d*d/(8*M2)
  return dict(P2_upper=up(M2),W2_upper=up(4*M2),weak_epsilon_KL_coefficient_lower=lo(weak),weak_g_KL_coefficient_lower=lo(weak/ii(g*g)))
 rows.append(dict(R=R,h='.004',epsilon_definition='g_actual=epsilon * frozen_binary_g; uniform gradient field slope arbitrary',g=str(g),camera_raw_complex_noise=[str(t)for t in nu],signed_weak_difference_lower=lo(d),actual_noise=bound(1),conservative_double_noise=bound(2),finite_h_sha256=hashlib.sha256((P/f'FINITE_TRIAD_TIGHT_R{R}.json').read_bytes()).hexdigest()))
 print(rows[-1],flush=True)
(P/'FINITE_TRIAD_WEAK_KL_R45.json').write_text(json.dumps(dict(scope='actual passive weak epsilon finite-lag B triad, original two of five frames; coefficient lower only; no finite-drive or scale exponent',rows=rows),indent=2)+'\n')
