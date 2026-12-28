"""Update original strict one-edge certificate using exact CRT fourth moments."""
from mh_weak_B_short_time_refine import *
from pathlib import Path
from mpmath import iv
from math import nextafter,inf
iv.dps=50;I=iv.mpf
def numlow(z):return nextafter(float(z.a),-inf)
def numup(z):return nextafter(float(z.b),inf)
def run():
 data=json.loads(Path('fn_field_L4/TAYLOR4_COMPARISON.json').read_text())['rows']
 ma=1-I('.0664526566644');records=[]
 for r in data:
  c=F(str(r['target']));m,v=wick_mom(c,finite_damping=True)
  cv=I(str(nextafter(r['CV_upper'],inf)));val=ma*fi(m)-iv.sqrt(fi(v))*iv.sqrt(1+cv*cv-ma*ma)
  records.append(dict(target=float(c),CV_upper=numup(cv),accepted_T_lower=numlow(val)))
 # static term may use different Gaussian references simultaneously: it is the same physical expectation.
 best=max(records,key=lambda r:r['accepted_T_lower']);stat=I(str(best['accepted_T_lower']));cv=I('.3509560911962083')
 rho=iv.sqrt(1+cv*cv)
 gate_ref=(-I('.000003358')-cv*I('.000004675')-rho*I('.000211432'))/2
 old=json.loads(Path('MH_WEAK_B_GATE_ONE_EDGE_FINAL.json').read_text())
 rem=sum(I(str(r))for r in old['gaussian_remainder_components_upper'].values())
 cross=I('.0003610415149');price=rho*rem;J=stat-cross+gate_ref-price
 result=dict(scope='original one-edge B reference damping weights; strictly refined with exact L4 tilted Gaussian, actual four-step plus prepared source not yet covered',static_reference_options=records,best_accepted_static=best,source_density_cv=numup(cv),reference_gate_lower=numlow(gate_ref),real_remainder_budget=numup(price),cross_price=numup(cross),J_over_h_lower=numlow(J),four_times_reference_J_lower=numlow(I('.004')*J))
 print(result['best_accepted_static'],result['J_over_h_lower'],result['four_times_reference_J_lower'],flush=True)
 Path('MH_WEAK_B_GATE_ONE_EDGE_L4_REFINE.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':run()
