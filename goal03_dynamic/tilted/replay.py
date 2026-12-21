"""Fresh-process replay. Full mode also checks the individual coupled moments."""
from pathlib import Path
import sys,subprocess,json,os
from hashlib import sha256
here=Path(__file__).resolve().parent
d=here.parent
assert __debug__
def execute(script,*args):
    return subprocess.check_output([sys.executable,'-B','-X','utf8',str(d/(script+'.py')),*args],
        cwd=d.parent,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1'))
def load(key):
    return json.loads((d/(key+'.json')).read_bytes())
def check(code,name=None,*args):
    v=json.loads(execute(code,*args))
    assert v==load(name or code),code
    print('Checked',name or code,flush=True)
def verify():
    for row in (here/'SHA256SUMS').read_text('utf8').splitlines():
        h,p=row.split('  ',1)
        assert sha256((d.parent/p).read_bytes()).hexdigest()==h,p
    if '--full' in sys.argv:
        check('tilted_hs/coeff')
        check('tilted_hs/hs','tilted_hs/checked')
        check('tilted_hs/audit')
        check('tilted_hs/column/rows')
        check('tilted_hs/column/hs3','tilted_hs/column/checked')
        check('tilted_noise/price_zero','tilted_noise/checked')
    check('tilted/planes','tilted/checked')
    check('tilted/mixed')
    if '--full' in sys.argv:
        amounts=json.loads(execute('tilted_jac/check'))
        assert amounts=={k:load('tilted_jac/'+k) for k in ('checked','row')}
        for name in ('source','direct','single','terminal','force'):
            check('tilted/fields','tilted/'+name,name)
        for name in ('mark','gauss','early'):
            check('tilted/early','tilted/'+name,name)
    check('tilted/score')
    print(execute('tilted/recheck').decode().strip(),flush=True)
    if '--full' in sys.argv:check('tilted/prices','tilted/pairs','--pairs')
    check('tilted/prices')
    check('tilted/combine','tilted/combined')
    t=load('tilted/combined')
    assert not t['gate_D'] and not t['reopen']
    print('Six-zero bound',t['full']['sector_upper'],'No reopening. Gate D NOT PASSED.')
if __name__=='__main__':verify()
