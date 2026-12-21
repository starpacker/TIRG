"""Recompute the cubic-mean orbits in both directions and the signed partitions."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'free_mean'))
from replay import manifest,parallel,audit,check,data
if __name__=='__main__':
    manifest(here)
    full='--full' in sys.argv
    tests=[('cubic_mean/terms','cubic_mean/extra'),('cubic_mean/forward','cubic_mean/verified'),
           ('cubic_mean/combine','cubic_mean/combined')]
    parallel(tests)
    if full:audit('cubic_control/verify')
    checks=[('five_signed/verify','five_signed/final','--detuning'),
            ('five_signed/floor',)]
    if full:checks.extend([('five_signed/transport',),('five_signed/linear',),
                            ('five_signed/prepare','five_signed/prepared'),
                            ('five_signed/verify','five_signed/verified')])
    parallel(checks)
    assert data('cubic_mean/combined')['full_sign'] is None
    print('Complement and complete stationary sign remain unknown.')
