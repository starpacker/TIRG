"""Reproduce signed low/high projections and the joint history price."""
from pathlib import Path
import sys,tempfile
hereN=Path(__file__).resolve().parent
sys.path.insert(0,str(hereN.parent/'free_mean'))
from replay import *
def make_band(space):
    # Same fresh interpreter and dependencies as density_high/verify.py.
    sys.path.insert(0,str(d/'density_band'))
    sys.path.insert(0,str(d/'density_high'))
    from verify import large
    large(space)
def replay_large(ov,space,build=True):
    if build:
        make_band(space)
        audit('density_overlap/source',str(ov))
        check('density_overlap/exact','density_overlap/checked','--scratch',str(ov),'--diagnostic')
    check('density_project/cross','density_project/cross',str(ov),str(space))
    check('density_project/inverse','density_project/inverse',str(space))
    check('density_negative/low','density_negative/cross',str(ov),str(space))
    check('density_negative/full','density_negative/inverse',str(space),'--verify')
    check('density_negative/recheck','density_negative/independent',str(space))
if __name__=='__main__':
    manifest(hereN)
    if '--full' in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-joint-')as a,tempfile.TemporaryDirectory(prefix='tirg-spectral-')as b:
            replay_large(Path(a),Path(b))
    elif '--reuse' in sys.argv:
        k=sys.argv.index('--reuse')
        replay_large(Path(sys.argv[k+1]),Path(sys.argv[k+2]),False)
    audit('density_current_check/verify')
    check('density_project/charge','density_project/checked')
    check('density_negative/full','density_negative/checked')
    print('Only the listed histories and 5497 nonconstant projections have been charged.')
