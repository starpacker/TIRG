from pathlib import Path
from hashlib import sha256
import subprocess,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'stein'))
from verify import test
if __name__=='__main__':
    assert __debug__
    for line in (here/'SHA256SUMS').read_text('utf8').splitlines():
        digest,p=line.split('  ',1)
        assert sha256((here.parents[1]/p).read_bytes()).hexdigest()==digest,p
    subprocess.check_call([sys.executable,'-B','-X','utf8',str(here.parent/'strong_control/verify.py')])
    test('strong_control_review/verify','strong_control_review/checked')
    test('lsi_ratio/check')
    d=test('rates/table')
    print('All-time bounds',d['rate'],'Gate D NOT PASSED.')
