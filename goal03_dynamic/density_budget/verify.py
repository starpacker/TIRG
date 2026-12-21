"""Replay the stationary cycle after the complete octet solve."""
from pathlib import Path
import sys,tempfile
s=Path(__file__).resolve().parent
sys.path.insert(0,str(s.parent/'free_mean'))
from replay import *
def cycle(w):
    audit('density_third/third')
    audit('density_third/lower')
    audit('density_third/rise',w,'--export')
    audit('density_third/verify',w)
    h=data('density_third/rise')['sha256']
    check('density_cycle/reduce7','density_cycle/checked',w,h)
    check('density_cycle/down','density_cycle/down',w)
    for part in ('six','seven'):audit('density_cycle8/cycle',w,part,'--export')
    audit('density_cycle8/check',w)
    check('density_budget/tail','density_budget/tail',w)
    check('density_cycle/rise9','density_cycle/rise9',w)
if __name__=='__main__':
    manifest(s)
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-cycle-')as tmp:
            audit('density_pair7/verify','--keep',tmp)
            audit('density_oct/verify','--build',tmp)
            cycle(Path(tmp))
    if '--from-octet'in sys.argv:cycle(Path(sys.argv[sys.argv.index('--from-octet')+1]))
    check('density_budget/low')
    check('density_cycle/lower')
    check('density_budget/account','density_budget/checked')
    check('density_budget/joint')
    audit('density_outer/verify')
    audit('density_current_delta/verify')
    print('All T_h ranks included. Histories below five ordinary uniform slots remain open.')
