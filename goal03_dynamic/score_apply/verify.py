"""Replay the additional physical field and sensitivity inequalities."""
from pathlib import Path
from hashlib import sha256
import sys,subprocess
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'stein'))
from verify import test
if __name__=='__main__':
    assert __debug__
    for line in (here/'SHA256SUMS').read_text('utf8').splitlines():
        h,p=line.split('  ',1)
        assert sha256((here.parents[1]/p).read_bytes()).hexdigest()==h,p
    if '--full' in sys.argv:
        subprocess.check_call([sys.executable,'-B','-X','utf8',str(here.parent/'grad_y_ext/verify.py')])
        test('u_project/bound','u_project/checked')
        test('score_pde/check','score_pde/checked')
        test('score_apply/static')
    s=test('score_apply/account')
    assert not s['reopen'] and not s['gate_D']
    print('Only six centered zero legs',s['sector_upper'],'Gate D NOT PASSED.')
