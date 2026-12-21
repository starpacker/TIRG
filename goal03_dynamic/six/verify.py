"""Rebuild the two exact kernels, both reviews and the shared static budget."""
import subprocess,sys,json
from hashlib import sha256
from pathlib import Path
here=Path(__file__).resolve().parent
d=here.parent
def run(name):
    return subprocess.check_output([sys.executable,'-B','-X','utf8',str(d/(name+'.py'))],cwd=d.parent)
def test(name,out):
    r=json.loads(run(name))
    assert r==json.loads((d/(out+'.json')).read_bytes()),name
    print('Reproduced',out,flush=True)
    return r
if __name__=='__main__':
    assert __debug__
    for row in (here/'SHA256SUMS').read_text('utf8').splitlines():
        h,k=row.split('  ',1)
        assert sha256((d.parent/k).read_bytes()).hexdigest()==h,k
    print(run('six_review/verify').decode('utf8').strip(),flush=True)
    test('six/kernel','six/kernel')
    test('six_reverse_review/verify','six_reverse_review/verified')
    test('six_static/check','six_static/checked')
    a=test('six/account','six/account')
    assert not a['gate_D'] and not a['reopen'] and a['actual_drift_price'] is None
    print('Static part <=',a['static_abs_upper'],'drift weights <=',a['drift_l1_upper'])
    print('Drift correlations OPEN. Gate D NOT PASSED.')
