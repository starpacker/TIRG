"""Directed improved accepted T and existing one-edge proof recombination.
Only stronger density comparator; all physical kernel/earlier error bounds unchanged.
"""
import sys,json,math
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
sys.path.insert(0,str(Path(__file__).parent.parent))
from mh_weak_B_short_time_refine import wick_mom
iv.dps=50
I=iv.mpf
def fi(x):return I(x.numerator)/x.denominator
def lo(x):return math.nextafter(float(x.a),-math.inf)
def up(x):return math.nextafter(float(x.b),math.inf)
P=Path(__file__).parent
rows=json.loads((P/'TAYLOR4_COMPARISON.json').read_text())['rows'];rmax=I('0.0664526566644');ma=1-rmax
out=[]
for row in rows:
 target=F(str(row['target']));cv=I(str(math.nextafter(row['CV_upper'],math.inf)))
 for dam in (False,True):
  m,var=wick_mom(target,finite_damping=dam)
  ans=ma*fi(m)-iv.sqrt(fi(var))*iv.sqrt(1+cv*cv-ma*ma)
  out.append(dict(target=float(target),kind='finite_damping'if dam else 'short',CV_upper=up(cv),accepted_static_lower=lo(ans)))
best={k:max((r for r in out if r['kind']==k),key=lambda x:x['accepted_static_lower'])for k in ('short','finite_damping')}
same=next(r for r in out if r['target']==1.8 and r['kind']=='finite_damping')
# Use static best source independently; remainder certs all frozen c=1.8.
# Old one edge final inputs exactly preserved; only stronger CV and T.
q=json.loads((P.parent/'MH_WEAK_B_GATE_ONE_EDGE_FINAL.json').read_text())
cv=I(str(math.nextafter(next(r['CV_upper']for r in rows if r['target']==1.8),math.inf)));rho=iv.sqrt(1+cv*cv)
static=I(str(math.nextafter(best['finite_damping']['accepted_static_lower'],-math.inf)))
cross=I('.0003610415149');mean_nu_lower=I('-.000003358');centered=I('.000004675');B=I('.000211432')
price=rho*sum(I(str(math.nextafter(v,math.inf)))for v in q['gaussian_remainder_components_upper'].values())
gate_ref=(mean_nu_lower-cv*centered-rho*B)/2
J=static-cross+gate_ref-price
out0=dict(scope='stronger density comparison and directed recombination of frozen actual one-edge proof; four-step and Gate D still unproved',rejection_upper=float(rmax.b),accepted_static_same_c18=same,best_accepted_static=best,
  source_cv18=up(cv),old_J_over_h_lower=q['J_over_h_lower'],new_J_over_h_lower=lo(J),new_J_lower=lo(J*I('.001')),reference_gate_lower=lo(gate_ref),physical_price_upper=up(price),rows=out)
print({k:v for k,v in out0.items()if k!='rows'},flush=True);(P/'ACCEPTED_STATIC_UPDATE.json').write_text(json.dumps(out0,indent=2)+'\n')
