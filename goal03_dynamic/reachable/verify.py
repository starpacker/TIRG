"""End-to-end read-only replay of the support-preserving two-insertion calculation."""
from pathlib import Path
import sys,os,subprocess,json
from hashlib import sha256
d=Path(__file__).resolve().parent.parent
def replay(name,expect=None,*args):
    out=subprocess.check_output([sys.executable,'-B','-X','utf8',str(d/(name+'.py')),*args],
        cwd=d.parent,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1'))
    if expect!='-':
        actual=json.loads(out)
        ref=json.loads((d/((expect or name)+'.json')).read_bytes())
        assert actual==ref,name
    print('Verified',expect if expect and expect!='-' else name,flush=True)
if __name__=='__main__':
    assert __debug__
    for line in (d/'reachable/SHA256SUMS').read_text('utf8').splitlines():
        h,key=line.split('  ',1)
        assert sha256((d.parent/key).read_bytes()).hexdigest()==h,key
    if '--full' in sys.argv:
        for n in ('8','7'):replay('twice/exposure','twice/exposure'+n,n)
        replay('twice/reverse')
        replay('return2/check','return2/checked')
        replay('dual2/source','-')
        replay('dual2/source','-','--seven')
        replay('reachable/combine')
        replay('reachable/combine','reachable/fitted','--fit')
    replay('dual2/dual')
    replay('dual2/dual','dual2/joint','--joint')
    replay('reachable/dual')
    replay('reachable/account')
    print('No true remainder bound. Stationary A sign OPEN. Gate D NOT PASSED.')
