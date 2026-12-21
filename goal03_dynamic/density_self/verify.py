"""Replay the degree-six elimination, preserving the low-order feedback."""
from pathlib import Path
import sys
s6=Path(__file__).resolve().parent
sys.path.insert(0,str(s6.parent/'free_mean'))
from replay import *
if __name__=='__main__':
    manifest(s6)
    full='--full'in sys.argv
    parallel([(None,'density_middle_check/energy'),(None,'density_middle_check/independent'),
        ('density_middle/audit6','density_middle/audit'),('density_self/iterate','density_self/checked'),
        ('density_self/returned',),(None,'density_ladder/verify',*(['--full']if full else []))])
    if full:check('density_middle/run6','density_middle/checked')
    H=F(data('density_self/checked')['residual']['negative'])
    E=F(data('density_high/summary')['bands']['144']['energy'])
    assert E*H*H<F('.000001511')**2
    print('The other Hermite orders and histories still require their own prices.')
