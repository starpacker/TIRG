"""Replay the reoptimized low projection, retaining signs on both bands."""
from pathlib import Path
import sys,tempfile
s=Path(__file__).resolve().parent
sys.path.insert(0,str(s.parent/'free_mean'))
from replay import *
def large(ov,space,dest,build=True):
    if build:
        sys.path.insert(0,str(d/'density_band'))
        sys.path.insert(0,str(d/'density_high'))
        from verify import large as make
        make(space)
        audit('density_overlap/source',ov)
        check('density_lowplan/reprice','density_lowplan/checked','--scratch',ov,'--diagnostic',dest)
    check('density_lowplan/low_check','density_lowplan/low_checked',ov,dest)
    check('density_reprice/project','density_reprice/cross','density_reprice','cross',dest,space)
    check('density_reprice/project','density_reprice/inverse','density_reprice','verify',space)
    check('density_reprice/radix','density_reprice/independent',space,'density_reprice')
if __name__=='__main__':
    manifest(s)
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-low-')as t:
            paths=[Path(t)/a for a in ('ov','space','dest')]
            for p in paths:p.mkdir()
            large(*paths)
    elif '--reuse' in sys.argv:
        i=sys.argv.index('--reuse')
        large(*map(Path,sys.argv[i+1:i+4]),build=False)
    check('density_reprice/cost','density_reprice/checked')
    print('Common low projection only. Unpriced orders and histories can change the sign.')
