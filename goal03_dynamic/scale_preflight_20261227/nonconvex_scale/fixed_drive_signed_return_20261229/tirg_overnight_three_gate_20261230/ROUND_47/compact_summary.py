"""Keep derived scalar estimates only; no trajectory samples or raw files."""
from pathlib import Path
import json
p=Path(__file__).parent
d=json.loads((p/'RESULTS.json').read_text())
keys=['Lambda','B','chi','needed_D_if_Markov','risk','risk_stationary_discrepancy','upper_curvature_defect',
      'upper_curvature_defect_moment','q_stationary_IBP_discrepancy','finite_window_endpoint_correction',
      'endpoint_corrected_stationarity_discrepancy','nominal_martingale_sd_of_identity','euler_increment_residue_proxy',
      'increment_proxy_identity_remainder','normalized_increment_residue_second','normalized_increment_residue_lag1_correlation',
      'marginal_fisher_lower_score_objective']
def sm(a): return {k:{j:round(a[k][j],9) for j in ['mean','min','max','negative_fraction']} for k in keys}
def mini(a):return {j:round(a[j],9) for j in ['mean','min','max','negative_fraction','q025','q975']}
out={k:d[k] for k in ['scope','provenance','paired_coarse_fine_diagnostic','paired_mass_diagnostic']}
out['rows']=[]
for r in d['rows']:
    s=r['curvature_summary']; m=r['score_matching_summary']
    item={k:r[k] for k in ['R','tau','rate','degree']}
    item['drift_summary']={k:v for k,v in sm(s).items() if r['degree']==3 or k in ['upper_curvature_defect','upper_curvature_defect_moment','risk','needed_D_if_Markov','risk_stationary_discrepancy']}
    item['score_matching_moment_upper']=mini(m['upper_curvature_defect_moment'])
    item['chain_resampling_not_CI']=mini(s['resample_of_crossfit_held_chain_scores_not_CI'])
    item['half_summary']=mini(s['heldout_half_scores'])
    item['fixed_block_summary']=mini(s['fixed_16_time_block_scores'])
    item['finite_lag_tests']=[dict(physical_lag=v['physical_lag'],mean=round(v['scaled_summary']['mean'],9),min=round(v['scaled_summary']['min'],9),max=round(v['scaled_summary']['max'],9),half_max=round(v['half_summary']['max'],9),g_predictor_mean=round(v['small_lag_g_summary']['mean'],9)) for v in r['lag_tests']]
    if r['degree']==3:
        item['held_chains']=[dict(held_chain=v['held_chain'],**{k:round(v['all'][k],9) for k in keys}) for v in r['curvature']]
    out['rows'].append(item)
(p/'SUMMARY.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
