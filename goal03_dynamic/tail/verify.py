"""Check the charged uniform history estimate and companion Gaussian graph bounds."""
from hashlib import sha256
from pathlib import Path
import json,subprocess,sys
here=Path(__file__).resolve().parent
d=here.parent
def execute(p,*args):
    return subprocess.check_output([sys.executable,'-B','-X','utf8',str(d/(p+'.py')),*args],cwd=d.parent)
def test(p,target=None):
    name=(target or p)+'.json'
    data=json.loads(execute(p))
    assert data==json.loads((d/name).read_bytes()),p
    print('Reproduced',name,flush=True)
    return data
if __name__=='__main__':
    assert __debug__
    for line in (here/'SHA256SUMS').read_text('utf8').splitlines():
        h,p=line.split('  ',1)
        assert sha256((d.parent/p).read_bytes()).hexdigest()==h,p
    test('six_static2/check','six_static2/checked')
    test('six_defect/static_mom','six_defect/static')
    test('tail/lyapunov')
    test('tail_cv/verify','tail_cv/checked')
    for name in ('shell','weighted','history','lyap_price','reverse'):
        test('six_defect/'+name)
    r=test('tail/account')
    assert not r['gate_D'] and not r['reopen']
    print('Six centered legs <=',r['full_six_centered_abs_upper'],flush=True)
    args=() if '--full' in sys.argv else ('--quick',)
    print(execute('third_cv/verify',*args).decode().strip())
    print('Gate D NOT PASSED.')
