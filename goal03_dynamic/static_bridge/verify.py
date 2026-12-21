"""Recompute three distinct groupings of A. Never triangle-sum overlapping terms."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'free_mean'))
from replay import manifest,parallel,data,F
assert __debug__
def run(full):
    manifest(here)
    work=['bridge','top','reduced','dual','sphere']
    if full:work.extend(['gaussian','screen','cert'])
    flags=['--full'] if full else []
    parallel([('static_bridge/'+k,) for k in work]+[(None,k+'/verify',*flags) for k in ('finite_curl','five_zero')])
    d=data('static_bridge/dual')
    assert F(d['density_mismatch_lower'])>F('.09154')>F('.061864')>F(d['necessary_multiplier_upper'])
    s=data('static_bridge/sphere')
    assert s['pivots']==18 and s['sign'] is None
    a=data('free_mean/account')
    assert F(d['assumed_available_K_minus_six'])==F(a['partial_lower'])
    r=data('static_bridge/reduced')
    assert r['calibration_matches'] and r['physical_mu_transfer_unpriced']
    print('Conditional room including the Gaussian center, in units of 1e-6:',
          float((F(a['partial_lower'])+F(r['cutoff_to_second_Gaussian'][0]))*10**6))
    print('The remaining signed contribution is unknown.')
if __name__=='__main__':run('--full' in sys.argv)
