"""Check the weighted current, the residual velocity ball, and the unchanged source."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'free_mean'))
from replay import *
if __name__=='__main__':
    manifest(root)
    parallel([('density_current/audit','density_current/verified'),('density_current/form',),
              (None,'density_multiplier_t/toy')])
    if '--full' in sys.argv:
        parallel([(None,'density_multiplier_t/prepare'),(None,'density_multiplier_t/reprice'),
                  (None,'density_multiply/price')])
    check('density_current/price_score','density_current/price')
    check('density_current/account')
    print('Covers the same histories and equal-time ranks as density_peak.')
