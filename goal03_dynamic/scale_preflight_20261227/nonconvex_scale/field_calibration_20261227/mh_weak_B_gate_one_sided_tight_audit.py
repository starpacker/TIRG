"""One-sided true-gate lower: avoid paying full absolute reference norm.
Reference W_l and signed P_ref use the same Gaussian proposal for mean only."""
from mh_weak_B_gate_local5_low_product import *
from mpmath import iv
from collections import Counter
from math import factorial
iv.dps=50;I=iv.mpf
def ir(v):return I(v.numerator)/v.denominator
def main():
 W,P=exact_build();ph=harmonic_wick(P);low={}
 # Local5+B1 lower Wick coeff from audited sparse long double generator.
 # Convert decimal strings to exact rational, guard coefficient errors by mass.
 for l in Path('MH_WEAK_B_GATE_QUINTIC_B1_LOW.txt').read_text().splitlines():
  d,k,c,a=l.split();d=int(d);t=decode(int(k),d);t=tuple(i if i<N else i+N for i in t)
  if d==3:low[t]=[F(c),F(a)]
 for t,c in ph.items():
  if len(t)!=3:continue
  v=low.setdefault(t,[F(0),F(0)]);v[0]+=c;v[1]+=abs(c)
 mean=I(0);match=0
 for t,c in W.items():
  # Pair same noise (replace W noise1 with reference noise2) and opposite modes.
  tt=tuple(sorted(int(rev[i if i<N else i+N])for i in t))
  if tt not in low:continue
  q,ab=low[tt];norm=math.prod(srat[i]for i in t)
  for n in Counter(t).values():norm*=factorial(n)
  eps=ab*F(1,10**6)
  mean+=ir(c*norm)*I([ir(q-eps).a,ir(q+eps).b]);match+=1
 # Source density CV bound only affects conditional signed mean; its L2 <= independent product L2.
 data=json.loads(Path('MH_WEAK_B_GATE_REFERENCE_MEAN_SAME_NOISE_AUDIT.json').read_text())
 centered=iv.sqrt(sum(I(str(r['upper']))*I('1.000001')for r in data['rows'] if r['degree']!=0))
 B=I('.000211431760');cv=I('.673353342');L=iv.sqrt(1+cv**2)
 mean_mu_lower=mean-cv*centered;abs_mu_upper=L*B
 # Arbitrary actual acceptance weight a(x,Z) in [0,1]; reference u(x,Z) can use same noise:
 # a u >= (u-|u|)/2. Remaining actual polynomials are separately bounded.
 gate_ref_lower=(mean_mu_lower-abs_mu_upper)/2
 margin=I('.0003398630565')+gate_ref_lower
 rem_ref=margin/L
 out=dict(scope='rigorous one-sided reference contribution, actual gate a in [0,1], same proposal Gaussian for signed mean; actual nonlinear differences still to pay',matched_W_terms=match,reference_mean_interval=[float(mean.a),float(mean.b)],centered_reference_mean_L2_upper=float(centered.b),physical_mean_lower=float(mean_mu_lower.a),physical_abs_upper=float(abs_mu_upper.b),reference_gate_lower=float(gate_ref_lower.a),physical_remaining_margin=float(margin.a),gaussian_remaining_margin=float(rem_ref.a))
 print(out);Path('MH_WEAK_B_GATE_ONE_SIDED_TIGHT_AUDIT.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
