"""Deterministic preflight (no new physical trajectories; no confirmation)."""
import json, math
from pathlib import Path
from decimal import Decimal as D,localcontext
root=Path('/tmp/tirg-active')
old=json.load(open(root/'goal03_dynamic/density_hist_poisson/movie.json'))
b=json.load(open(root/'goal03_dynamic/density_replica/movie.json'))
new=json.load(open('/tmp/tirg-direct-rank-20261227/joint_terminal_third_tail_price.json'))
with localcontext() as c:
 c.prec=55
 al=D(old['movie']['camera_KL_nats']['A']['I_0_ss'][0]); au=D(new['upper'])
 bl=D(old['movie']['camera_KL_nats']['B']['I_0_ss'][0]); bu=D(b['B']['price']['upper'])
 lo=(al/bu**2).ln(); hi=(au/bl**2).ln()
 wA=(au/al).ln();wB=2*(bu/bl).ln()
 rows=[]
 for scale in map(D,['2','3','5','10','100']):
  signal=scale.ln()/6
  # Preflight design: interval full width of DIFFERENCE less than candidate signal.
  # Equal camera multiplicative widths r, same two endpoint budgets:
  # width of delta R <= 6 ln r. This is sufficient resolution, not pass.
  r=(signal/6).exp()
  rows.append(dict(scale=str(scale),candidate_signal=float(signal),
                   camera_upper_lower_ratio=float(r),
                   symmetric_relative_halfwidth=float((r-1)/(r+1)),
                   current_R_width_over_signal=float((hi-lo)/signal)))
 out=dict(scope='single same-protocol continuous stationary development box; resolution design, not a 3D exponent prediction',
          KL_A=[str(al),str(au)],KL_B=[str(bl),str(bu)],R=[str(lo),str(hi)],R_width=str(hi-lo),
          A_log_width=str(wA),B_twice_log_width=str(wB),
          A_multiplicative_gap=str(au/al),B_multiplicative_gap=str(bu/bl),preflight=rows)
 print(json.dumps(out,indent=2));Path('preflight.json').write_text(json.dumps(out,indent=2)+'\n')
