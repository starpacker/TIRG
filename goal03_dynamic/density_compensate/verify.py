"""Replay the shifted active square and both scalar audits."""
from pathlib import Path
import sys
g=Path(__file__).resolve().parent
sys.path.insert(0,str(g.parent/'free_mean'))
from replay import *
if __name__=='__main__':
    manifest(g)
    check('density_compensate/gram_verify','density_compensate/positive')
    check('density_compensate/field')
    check('density_compensate/energy')
    for f in ['density_compensate_check/fields','density_compensate_check/score','density_small_k/direct']:audit(f)
    if '--full'in sys.argv:audit('density_high/verify','--full')
    print('The density bounds are for the same finite continuous stationary law.')
