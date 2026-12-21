"""Replay all adopted weighted-lag bounds and optionally the alternative rank experiments."""
from pathlib import Path
import sys,json,subprocess,os
from hashlib import sha256
here=Path(__file__).resolve().parent
d=here.parent
def replay(code,name=None):
    if name is None:name=code
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
    val=json.loads(subprocess.check_output([sys.executable,'-B','-X','utf8',str(d/(code+'.py'))],env=env,cwd=d.parent))
    assert val==json.loads((d/(name+'.json')).read_bytes()),code
    print('Reproduced',name,flush=True)
    return val
if __name__=='__main__':
    assert __debug__
    for line in (here/'SHA256SUMS').read_text('utf8').splitlines():
        h,key=line.split('  ',1)
        assert sha256((d.parent/key).read_bytes()).hexdigest()==h,key
    replay('lag_cv/check','lag_cv/checked')
    replay('early_cv/cubic')
    replay('lag_early/weighted')
    replay('lag_late/pure')
    replay('lag_cv/review')
    r=replay('lag_early/account')
    print('One cut integral',r['integrated_cut_upper'],'remaining channels OPEN',flush=True)
    assert not r['gate_D'] and not r['reopen']
    if '--full' in sys.argv:
        replay('late_cv/fallback')
        replay('dual_cv_review/early')
        replay('dual_cv_review/late')
        replay('transverse_cv/make','transverse_cv/analytic')
        replay('transverse_cv/direct')
        replay('transverse_cv/forces')
        replay('late_cv/direct')
        replay('late_cv/strong')
    print('Gate D NOT PASSED. No new physical paths.')
