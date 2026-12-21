"""Reproduce two-propagation kernels, transfer algebra, and all physical charges."""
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
        for code in ('stein_leg/terms','stein_leg/check:checked','stein_perp/coupled:checked','stein_perp/weighted',
                  'stein_perp_review/check:verified','force_review/kernels','force_review/cross_new:rms',
                  'force_review/weighted_force:high','force_review/single:high2',
                  'mark_drift/check_dir:checked','mark_drift/forward','grad_y/field','grad_y/transfer'):
            fn,_,name=code.partition(':')
            test(fn,fn.split('/')[0]+'/'+name if name else None)
    test('collapse/kernel2','collapse/kernels')
    test('collapse/second','collapse/two')
    test('collapse_review/check','collapse_review/verified')
    for code in ('velocity','moments','estimate','transport'):
        test('collapse/'+code)
    s=test('collapse/account')
    if '--full' in sys.argv:
        test('collapse_review/transfer')
        test('pair_force/measure','pair_force/direct')
        test('pair_force/one')
    s=test('collapse/paired')
    assert not s['reopen'] and not s['gate_D']
    print('Only six centered zero legs',s['moved']['sector_upper'],'Gate D NOT PASSED.')
