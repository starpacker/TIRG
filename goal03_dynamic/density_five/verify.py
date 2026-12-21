"""Verify the two overlapping time groupings separately."""
from pathlib import Path
import sys
home5=Path(__file__).resolve().parent
sys.path.insert(0,str(home5.parent/'free_mean'))
from replay import *
if __name__=='__main__':
    manifest(home5)
    full='--full' in sys.argv
    if full:
        parallel([('density_five/time5','density_five/channels'),('density_five/filter','density_five/packet')])
        parallel([('density_five/wickbank','density_five/matrices'),('density_five/collapse','density_five/prices')])
    check('density_five/price','density_five/dynamic')
    check('density_five/combine','density_five/combined')
    audit('density_five_check/verify')
    audit('density_five_audit/verify',*(['--full']if full else []))
    print('Only the post-onset component is added to the static ledger.')
