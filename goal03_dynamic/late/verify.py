"""Check stationary late gradients, transfers, and the ablations."""
from pathlib import Path
from hashlib import sha256
import sys,subprocess
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'strong_score'))
sys.path.insert(0,str(here.parent/'stein'))
from verify import test
if __name__=='__main__':
    assert __debug__
    for row in (here/'SHA256SUMS').read_text().splitlines():
        h,p=row.split('  ',1)
        assert sha256((here.parents[1]/p).read_bytes()).hexdigest()==h,p
    test('decay_lag/verify','decay_lag/checked')
    if '--full' in sys.argv:
        test('late_fields/check','late_fields/checked')
        test('joint_modes/directions','joint_modes/checked')
        test('joint_forces/force_modes','joint_forces/force_checked')
        test('late/pairs')
    test('late/prices')
    t=test('late/join','late/combined')
    subprocess.run([sys.executable,'-B','-X','utf8',str(here.parent/'late_fields/check_adjoint.py')],check=True)
    assert not t['gate_D'] and not t['reopen']
    print('Six-zero bound',t['full']['sector_upper'],'Gate D NOT PASSED.')
