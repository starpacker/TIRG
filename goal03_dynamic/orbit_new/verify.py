"""Replay the analytic moment and integrated physical prices."""
from pathlib import Path
import sys
from hashlib import sha256
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'stein'))
from verify import test
if __name__=='__main__':
    assert __debug__
    for line in (here/'SHA256SUMS').read_text('utf8').splitlines():
        h,p=line.split('  ',1)
        assert sha256((here.parents[1]/p).read_bytes()).hexdigest()==h,p
    if '--full' in sys.argv:
        test('stein_op/bound','stein_op/checked')
        test('stein_op_review/integer','stein_op_review/checked')
        for f in ('gram','angular','joint','single','column','block'):
            test('stein_diss/'+f)
        test('stein_diss_review/review','stein_diss_review/checked')
        test('force_mode/cross','force_mode/checked')
        test('orbit_new/reread','orbit_new/repriced')
        test('orbit_new/prices')
    s=test('orbit_new/account')
    assert not s['gate_D'] and not s['reopen']
    print('Only six centered zero legs',s['sector_upper'],'Gate D NOT PASSED.')
