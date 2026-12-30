"""Read completed original R4/R5/R6 developments. No integration."""
import json,sys
from pathlib import Path
base=Path('/workspace/scratch/4872c398e3bc')
pairs=[(4,'first_gate_R4_static_preflight_raw_20261230'),(5,'first_gate_R5_matched_raw_20261230'),(6,'first_gate_R6_matched_raw_20261230')]
rows=[]
for R,p in pairs:
 d=base/p
 if not (d/'RECEIPT.json').exists():continue
 r=json.loads((d/'RECEIPT.json').read_text())
 if not r['coarse_complete']:continue
 names=['NOMINAL_ANALYSIS.json','FEEDBACK_POSTHOC.json','HELDOUT_FORCE_POSTHOC.json','CLOCK_POSTHOC.json','CONDITIONAL_DRIFT_POSTHOC.json']
 if not all((d/n).exists() for n in names):continue
 rr=[json.loads((d/n).read_text())['rows'] for n in names]
 for s,f,h,c,v in zip(*rr):
  if s['tau'] not in (-.234,-.15625):continue
  assert len(set(x['tau'] for x in (s,f,h,c,v)))==1
  assert len(set(x['rate'] for x in (s,f,h,c,v)))==1
  rows.append(dict(R=R,rate=s['rate'],tau=s['tau'],m=s['m'],chi=s['chi'],xi_over_L=s['xi_over_L'],xi_length_in_s_space=2*3.141592653589793*R/9*s['xi_over_L'],ell=f['all']['ell'],B0=f['all']['B0'],loop_gain=f['all']['loop_gain'],net=f['all']['net_restoring'],B_A=f['all']['B_A'],B_G=f['all']['B_G'],B_C=f['all']['B_C'],low_B_AG=f['low_B_AG'],heldout_linear_D=h['fits'][0]['pooled_direct_risk'],heldout_cubic_D=h['fits'][1]['pooled_direct_risk'],nominal_critical_floor=v['all']['critical_D_floor_if_u_zero'],q_efold_s=c['q_pooled']['first_e_fold_s'],shell_efold_s=c['first_shell_pooled']['first_e_fold_s'],chain_chi=s['chain_chi']))
for a in rows:
 if a['R']==4: continue
 b=next(q for q in rows if q['R']==4 and q['rate']==a['rate'] and q['tau']==a['tau'])
 a['chi_ratio_R4']=a['chi']/b['chi'];a['xi_ratio_R4']=a['xi_length_in_s_space']/b['xi_length_in_s_space'];a['ratio_R2_benchmark']=(a['R']/4)**2
print(json.dumps(dict(scope='matched fixed physical time/step, finite burn development only; no asymptotic or stationarity certification',rows=rows),indent=2))
