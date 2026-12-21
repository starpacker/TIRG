"""Cold replay of generator, signed derivative prices and independent polynomial checks."""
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
    for code,target in [('a_global/bound','a_global/checked'),('a_global/verify',None),
                        ('fisher/check','fisher/checked'),('early_ibp/bound','early_ibp/checked'),
                        ('early_gauss/check','early_gauss/checked'),('balance/prices',None)]:
        test(code,target)
    t=test('balance/move')
    test('balance_check/audit','balance_check/checked')
    assert not t['gate_D'] and not t['reopen']
    print('Six centered zero modes',t['full']['sector_upper'],'Gate D NOT PASSED.')
