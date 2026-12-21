"""Replay both pricing methods, the path bound and the unchanged start laws."""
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
    full='--full' in sys.argv
    args=[sys.executable,'-B','-X','utf8']
    subprocess.check_call([*args,str(here.parent/'sensor_row/verify.py')]+(['--full'] if full else []))
    if full:
        test('feedback/flow_moments')
        test('feedback_review/verify','feedback_review/verified')
        subprocess.check_call([*args,str(here.parent/'feedback_op/verify.py')])
        test('feedback/cost')
        test('feedback/control')
        test('feedback_cost_review/verify','feedback_cost_review/checked')
    test('feedback/refined')
    s=test('feedback/budget')
    for k,t in s['camera_KL_nats'].items():print(k,t['I_0_ss'])
    print('One stationary box only. Gate D NOT PASSED.')
