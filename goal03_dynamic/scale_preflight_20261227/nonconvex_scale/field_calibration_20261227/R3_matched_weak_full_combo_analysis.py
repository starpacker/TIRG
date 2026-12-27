"""Analyze completed frozen R3 pilot, including conservative finite-window term.
No new trajectories or selection of a different witness.
"""
import json,hashlib
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy.stats import t
from passive_iid_static_certificate import lower_exp
def run():
 p=Path('R3_matched_weak_dev_202612270910_blocks');A=[];T=[]
 for seed in [914,915]:
  with np.load(p/f'block_202612270{seed}.npz') as d:A.append(d['coeff'].copy());T.append(d['times'].copy())
 assert np.array_equal(*T) and len(T[0])==300 and np.allclose(T[0],6+.02*np.arange(300))
 A=np.concatenate(A,axis=-1);n=A.shape[-1];assert n==16
 q=float(t.ppf(.975,n-1));a=A.mean(0);H=json.loads(Path('R3_weak_horizon_bound.json').read_text());r=F(H['r'])
 # The 300-term geometric sum is bounded above by the positive infinite geometric sum.
 z=1/lower_exp(r*F('.020'),80);den=300*(1-z);assert den>0
 rows=[]
 for row in H['rows']:
  c=float(F(row['c']))
  x=np.stack([a[:,0,3]+c*a[:,0,4]+c*c*a[:,0,5],a[:,1,1]+c*a[:,1,2]],axis=1)
  d=x[1]-x[0];mean=x[1].mean(-1);se=x[1].std(-1,ddof=1)/np.sqrt(n);delta=d.mean(-1);dse=d.std(-1,ddof=1)/np.sqrt(n);rad=q*se+abs(delta)+q*dse
  b=F(row['rows'][0]['first_exact'])/den;B=float(b);B=np.nextafter(B,np.inf);assert F(float(B))>=b
  rows.append(dict(c=c,full_combined_point=mean.tolist(),SE=se.tolist(),paired_delta=delta.tolist(),paired_SE=dse.tolist(),nominal_expanded=[(mean-rad).tolist(),(mean+rad).tolist()],B_analytic_mean_history_upper=float(B),B_nominal_plus_conditional_history=[float(mean[1]-rad[1]-B),float(mean[1]+rad[1]+B)],half_means=[(np.stack([aa[1,0,3]+c*aa[1,0,4]+c*c*aa[1,0,5],aa[1,1,1]+c*aa[1,1,2]])).mean(-1).tolist()for aa in [A[:150].mean(0),A[150:].mean(0)]]))
 old=json.loads(Path('R3_matched_weak_dev_202612270910_result.json').read_text())
 result=dict(scope='posthoc complete pilot full combined tangent, not new frozen test; exact conservative HH cancellation only at true stationary, here included as control variate. Conditional history bound segregated; nominal statistical and paired discretization expansion not rigorous. No KL, exponent or Gate D.',n=n,films_per_chain=300,rows=rows,A_SE_reduction=float(old['target']['level_SE'][1][0]/rows[1]['SE'][0]))
 Path('R3_matched_weak_full_combo_analysis.json').write_text(json.dumps(result,indent=2)+'\n');print(result)
if __name__=='__main__':run()
