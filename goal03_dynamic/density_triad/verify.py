"""Deterministic curvature replay and independent incoming and outgoing tests."""
import sys
from pathlib import Path
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'free_mean'))
from replay import *
if __name__=='__main__':
    manifest(home)
    check('density_triad/count')
    check('density_triad/solve')
    audit('density_triad_check/audit')
    audit('density_triad_check/independence')
    if '--high'in sys.argv:
        check('density_triad/high')
        audit('density_triad_check/forward')
    else:audit('density_triad_check/forward','--compare')
    if '--reuse'in sys.argv:
        i=sys.argv.index('--reuse')
        band,diag=sys.argv[i+1:i+3]
        audit('density_fenchel/compact',diag)
        audit('density_fenchel/correction',band)
        audit('density_mark_center/verify',band)
    for v in ('charge','audit'):audit('density_fenchel/'+v)
    for v in ('ledger','scalar'):audit('density_triad_check/'+v)
    check('density_triad/account')
    print('Positive stationary curvature and named partial sum only. Full exposure remains unsigned.')
