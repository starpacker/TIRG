"""Replay the true stationary history and the diagonal coercivity proof."""
from pathlib import Path
import sys
from hashlib import sha256
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'stein'))
from verify import test
if __name__=='__main__':
    assert __debug__
    for line in (here/'SHA256SUMS').read_text('utf8').splitlines():
        digest,p=line.split('  ',1)
        assert sha256((here.parents[1]/p).read_bytes()).hexdigest()==digest,p
    test('pair_orbit/check','pair_orbit/checked')
    for key in ('pair_balance/combined','burn_stein/diagonal','burn_stein/audit','burn_stein/transfer',
                'burn_stein/burn_prices','strong_score/source','strong_score/mark',
                'strong_static/score_audit','strong_static/stationary'):
        test(key)
    if '--full' in sys.argv:
        test('strong_score/early')
        test('strong_score/force')
    test('strong_score/units')
    t=test('strong_score/combine')
    assert not t['reopen'] and not t['gate_D']
    print('Full six-zero history',t['full']['sector_upper'],'Gate D NOT PASSED.')
