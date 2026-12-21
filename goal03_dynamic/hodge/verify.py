"""Run in the repository root. Pure replay of the stationary current calculation."""
from hashlib import sha256
from pathlib import Path
import subprocess,sys,json,os
here=Path(__file__).resolve().parent
d=here.parent
root=d.parent
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
def replay(src,result):
    out=subprocess.check_output([sys.executable,'-B','-X','utf8',str(d/(src+'.py'))],env=env,cwd=root)
    expected=json.loads((d/(result+'.json')).read_bytes())
    assert json.loads(out)==expected,src
    print('Reproduced',result,flush=True)
    return expected
if __name__=='__main__':
    assert __debug__
    for line in (here/'SHA256SUMS').read_text(encoding='utf8').splitlines():
        h,key=line.split('  ',1)
        assert sha256((root/key).read_bytes()).hexdigest()==h,key
    if '--full' in sys.argv:
        replay('hodge/flow','hodge/flow')
        replay('hodge/power','hodge/power')
        replay('hodge_force/check','hodge_force/checked')
        replay('hodge_force/transfer','hodge_force/transfer')
        replay('hodge_flow/bound','hodge_flow/checked')
        replay('hodge/sensor','hodge/sensor')
    replay('hodge_review/check','hodge_review/checked')
    replay('hodge_review/sensor_review','hodge_review/sensor_checked')
    a=replay('hodge/account','hodge/account')
    assert not a['reopen'] and not a['gate_D']
    print('Stationary only. V',a['V'])
    print('Camera KL', {k:v['I_0_ss'] for k,v in a['camera_KL_nats'].items()})
    print('Finite A pairing OPEN. No Gate D validation.')
