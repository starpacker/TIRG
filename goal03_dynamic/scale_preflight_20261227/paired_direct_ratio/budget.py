"""Illustrative error resolution only; single-box strict lower endpoints are not critical-scale data."""
import json,mpmath as mp
mp.mp.dps=60
A=mp.mpf('2.7721534e-9');B=mp.mpf('0.000050730700341198786')
rows=[]
for k in map(mp.mpf,['1.05','1.25','2','10']):
 signal=mp.log(k)/6
 # Near-four-dimensional values with epsilon=1 only as a resolution yardstick.
 ca=k**(-mp.mpf(7)/4);cb=k**(-mp.mpf(11)/12)
 # if total per-camera relative root error below e, max contrast error 6[-log(1-e)] < signal/2
 e=1-mp.exp(-signal/12)
 r=dict(scale_ratio=str(k),candidate_signal=mp.nstr(signal,16),candidate_cA=mp.nstr(ca,16),candidate_cB=mp.nstr(cb,16),equal_root_relative_max=mp.nstr(e,16),A_Dmax_delta0=mp.nstr(A*ca*ca*e*e,16),B_Dmax_delta0=mp.nstr(B*cb*cb*e*e,16),A_Dmax_half_denominator_budget=mp.nstr(A*ca*ca*(e/2)**2,16),B_Dmax_half_denominator_budget=mp.nstr(B*cb*cb*(e/2)**2,16))
 rows.append(r)
print(json.dumps(rows,indent=2));open('budget.json','w').write(json.dumps(dict(scope='Engineering benchmark, old original fixed-box lower bounds only; near-4D epsilon=1 is not physical 3D truth; no development scale data',rows=rows),indent=2)+'\n')
