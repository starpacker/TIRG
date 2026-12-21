"""Verify the combined partial with fresh and isolated readers."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'free_mean'))
from replay import parallel,audit,manifest,data,F
if __name__=='__main__':
    manifest(here)
    full='--full' in sys.argv
    parallel([('signed_caps/check','signed_caps/checked'),('signed_caps/audit','signed_caps/audited'),
              ('signed_caps/account','signed_caps/result'),('r_wick/bound','r_wick/checked')])
    audit('r_wick/verify',*(['--full'] if full else []))
    if full:audit('p_wick/audit')
    parallel([('a_tri/joint',)]+([('a_tri/check','a_tri/checked'),
              ('a_tri/sign','a_tri/signed')] if full else []))
    t=data('signed_caps/result')
    assert F(t['combined_partial_lower']['original'])>0
    assert F(t['combined_partial_lower']['72'])>F('2.5335e-6')
    assert t['full_sign'] is None and not t['reopen'] and not t['gate_D']
    print('All 19 selected projections plus J6 and curvature. Unselected and dynamic terms remain.')
