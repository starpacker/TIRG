"""All tests use frozen inputs. No path is generated."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'free_mean'))
from replay import manifest,parallel,data,F
if __name__=='__main__':
    manifest(here)
    flags=['--full'] if '--full' in sys.argv else []
    checks=[('zero_bridge/scalar',),('zero_bridge/affine',),('zero_bridge/physical',),
            (None,'five_force/verify',*flags)]
    if flags:
        checks.extend([('zero_bridge/kernel',),('zero_bridge/test','zero_bridge/orthogonal'),
                       ('zero_bridge/test','zero_bridge/orthogonal_large','--large')])
    parallel(checks)
    r=data('zero_bridge/physical')
    assert F(r['physical_partial_lower'])>F('1.31109721570340e-6')
    assert r['full_sign'] is None and not r['reopen'] and not r['gate_D']
    print('Physical partial only. The complement and complete stationary A remain unsigned.')
