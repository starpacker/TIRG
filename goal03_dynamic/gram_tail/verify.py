from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'free_mean'))
from replay import manifest,parallel,data,F
if __name__=='__main__':
    manifest(here)
    parallel([('gram_tail/cert','gram_tail/checked'),('gram_tail/audit','gram_tail/reviewed'),
              ('static_tail/check','static_tail/checked'),(None,'burn_stein/audit')])
    r=data('gram_tail/checked')
    assert F(r['physical_partial_lower'])>F('4.3103072e-6') and r['full_sign'] is None
    assert not r['gate_D'] and not r['reopen']
    print('Signed partial only. Full time-odd readout and original contrast unpaid.')
