from pathlib import Path
from hashlib import sha256
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'stein'))
from verify import test
if __name__=='__main__':
    assert __debug__
    for line in (here/'SHA256SUMS').read_text('utf8').splitlines():
        digest,p=line.split('  ',1)
        assert sha256((here.parents[1]/p).read_bytes()).hexdigest()==digest,p
    for key in ('burn/bernstein','burn/real_audit','burn_plus/verify','burn_plus/real_audit',
                'mix/boost','record/stream','record/rate'):
        test(key)
    test('record_check/check','record_check/checked')
    t=test('record/transfer')
    assert not t['gate_D'] and not t['reopen']
    print('Stationary B, KL per time liminf >=',t['KL_per_time_lb'],'Gate D NOT PASSED.')
