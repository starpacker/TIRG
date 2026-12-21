"""Run from the repository root. No physical draws or parameter fits."""
from pathlib import Path
from fractions import Fraction as F
import sys
from hashlib import sha256
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'tilted'))
from replay import check,load,execute
assert __debug__
def verify():
    manifest=here/'SHA256SUMS'
    for row in manifest.read_text('utf8').splitlines():
        h,p=row.split('  ',1)
        assert sha256((here.parents[1]/p).read_bytes()).hexdigest()==h,p
    full='--full' in sys.argv
    print(execute('controlled_tilt/verify',*(['--full'] if full else [])).decode().strip(),flush=True)
    if full:
        print(execute('tilted_dual/verify').decode().strip(),flush=True)
        check('diagonal_force/solve','diagonal_force/checked')
        check('diagonal_force/update','diagonal_force/pairs','--pairs')
        print(execute('diagonal_force/cross_check').decode().strip(),flush=True)
        check('transverse_tilt/verify','transverse_tilt/verified')
    check('diagonal_force/update','diagonal_force/prices')
    print(execute('diagonal_force/recheck').decode().strip(),flush=True)
    check('diagonal_force/join_cost','diagonal_force/combined')
    check('diagonal_force/budget','diagonal_force/table')
    t=load('diagonal_force/combined')
    assert not t['gate_D'] and not t['reopen']
    assert F(t['full']['sector_upper'])<F(t['fixed'])<F(t['dual_alone'])<F(t['prior'])
    print('Six-zero bound',t['full']['sector_upper'],'No reopening. Gate D NOT PASSED.')
if __name__=='__main__':verify()
