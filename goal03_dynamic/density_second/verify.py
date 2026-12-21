"""Test the stacked correction and its complete low generator feedback."""
from pathlib import Path
import sys,tempfile
s=Path(__file__).resolve().parent
sys.path.insert(0,str(s.parent/'free_mean'))
from replay import *
def full(work):
    check('density_second/refine','density_second/checked',work)
    check('density_second/rise','density_second/rise',work)
    check('density_second/lower','density_second/returned')
    check('density_patch/staged_transfer','density_patch/standalone','--build')
if __name__=='__main__':
    manifest(s)
    check('density_patch/batch','density_patch/joint')
    check('density_patch_exact/verify_lift','density_patch_exact/checked')
    check('density_second/account')
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-two-')as tmp:
            audit('density_pair7/verify','--keep',tmp)
            audit('density_seven_low/verify','--work',tmp)
            full(Path(tmp))
    if '--reuse'in sys.argv:full(Path(sys.argv[sys.argv.index('--reuse')+1]))
    print('Three higher orders remain outstanding, as do the other histories.')
