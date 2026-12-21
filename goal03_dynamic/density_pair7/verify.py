"""Recompute order seven and the subsequent order-six feedback."""
from pathlib import Path
import sys,tempfile
s7=Path(__file__).resolve().parent
sys.path.insert(0,str(s7.parent/'free_mean'))
from replay import *
def build(work):
    check('density_middle/source6','density_middle/sources',work)
    check('density_seven/prop','density_seven/checked','--work',work,'--save')
    check('density_pair7/solve','density_pair7/checked',work,'7','--save')
    check('density_pair7/return6','density_pair7/back',work,'--save')
def audit_all(work):
    for code in ('density_seven_check/archive','density_pair7_check/rows','density_pair7_check/totals'):
        audit(code,work)
if __name__=='__main__':
    manifest(s7)
    for code in ('density_seven_check/native','density_seven_check/rates',
                'density_pair7_check/rows','density_pair7_check/totals'):
        audit(code)
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-pair-')as folder:
            build(Path(folder))
            audit_all(Path(folder))
    if '--keep'in sys.argv:
        p=Path(sys.argv[sys.argv.index('--keep')+1])
        assert p.is_dir() and not any(p.iterdir())
        build(p)
        audit_all(p)
    E=F(data('density_high/summary')['bands']['144']['energy'])
    t=data('density_pair7/back')
    for a,b in [(data('density_pair7/checked')['residual_negative'],'.00000488'),
                (t['combined']['negative'],'2.382162')]:
        assert F(a)**2*E<F(b)**2
    print('Same-order solve verified. The cross-order terms are compulsory.')
