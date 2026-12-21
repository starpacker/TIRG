"""Replay the stationary comparison, matrix algebra and the physical history charge."""
from pathlib import Path
import json,subprocess,sys,os
from hashlib import sha256
here=Path(__file__).resolve().parent
d=here.parent
def run(code):
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    return json.loads(subprocess.check_output([sys.executable,'-B','-X','utf8',str(d/(code+'.py'))],
                                              cwd=d.parent,env=env))
def test(code,name=None,key=None):
    want=json.loads((d/((name or code)+'.json')).read_bytes())
    if key:want=want[key]
    got=run(code)
    if got!=want and code=='stein_noise_review/verify':
        # Each run independently checks the floating probes against the certified radius.
        for item,ref in zip(got.pop('probes'),want.pop('probes'),strict=True):
            assert max(abs(item[k]-ref[k]) for k in ref)<1.e-9
    assert got==want,code
    print('Reproduced',code,flush=True)
    return got
if __name__=='__main__':
    assert __debug__
    for line in (here/'SHA256SUMS').read_text('utf8').splitlines():
        h,p=line.split('  ',1)
        assert sha256((d.parent/p).read_bytes()).hexdigest()==h,p
    test('stein/form')
    for key in ('verify','real_test'):
        test('stein_cv/'+key,'stein_cv/checked',key)
    for code in ('noise','square','signed','transfer'):
        test('stein/'+code)
    test('stein_noise_review/verify','stein_noise_review/checked')
    test('stein_square_review/audit','stein_square_review/checked')
    if '--full' in sys.argv:
        test('stein_diss/price')
        test('six_j/obstruction')
        test('six_j/check','six_j/checked')
        test('weighted_cv/check','weighted_cv/checked')
    a=test('stein/apply','stein/applied')
    print('Six-mode history upper',a['sector_upper'],'Gate D NOT PASSED.')
    assert not a['gate_D'] and not a['reopen']
