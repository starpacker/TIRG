"""Check physical-layer stationary updates, the signed kernels and the three-law table."""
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
    subprocess.check_call([sys.executable,'-B','-X','utf8',str(here.parent/'vis_flow/verify.py'),*sys.argv[1:]])
    test('score_direct/verify','score_direct/verified')
    test('b_floor/bound','b_floor/checked')
    test('b_review/check','b_review/checked')
    test('joint/lag')
    test('joint/control_kl')
    t=test('joint/table')
    for k,v in t['camera_KL_nats'].items():print(k,v['I_0_ss'])
    print('Six zero legs',t['six_zero_sector_only'],'Gate D NOT PASSED.')
