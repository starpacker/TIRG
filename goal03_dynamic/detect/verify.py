"""Verify restart bounds and independent checks. No data generation."""
from pathlib import Path
from hashlib import sha256
import sys,subprocess
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'stein'))
from verify import test
if __name__=='__main__':
    assert __debug__
    for line in (here/'SHA256SUMS').read_text('utf8').splitlines():
        digest,p=line.split('  ',1)
        assert sha256((here.parents[1]/p).read_bytes()).hexdigest()==digest,p
    test('risk_check/check','risk_check/checked')
    t=test('detect/restarts')
    for code in ('check','test_statistic'):
        subprocess.check_call([sys.executable,'-B','-X','utf8',str(here/(code+'.py'))])
    assert not t['reopen'] and not t['gate_D']
    for k in 'AB':
        for law,v in t[k].items():print(k,law,v['necessary'],v['sufficient_LLR'],v['sufficient_score'])
    print('No critical scaling inference. Gate D NOT PASSED.')
