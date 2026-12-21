"""Reproduce the aggregate certificate, with optional raw orbit replay in fresh storage."""
from pathlib import Path
import json,sys,os,tempfile,subprocess
base=Path(__file__).resolve().parent
assert __debug__
def run(key,ref,*args):
    raw=subprocess.check_output([sys.executable,'-B','-X','utf8',str(base/(key+'.py')),*args])
    target=json.loads((base/(ref+'.json')).read_bytes())
    actual=json.loads(raw)
    assert target==actual,key
    print(key,'OK',flush=True)
if __name__=='__main__':
    os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    run('enclose','enclosed')
    if '--work'in sys.argv:
        d=Path(sys.argv[sys.argv.index('--work')+1]).resolve()
        with tempfile.TemporaryDirectory(prefix='tirg-endpoint-')as name:
            scratch=Path(name)
            g=scratch/'gradient'
            run('../density_full_mark/gradient','../density_full_mark/gradient',d,g)
            run('push','push',g,scratch/'drift')
            run('floor','floor',scratch/'drift',scratch/'control')
            run('exact_low','exact_low',scratch/'drift',scratch/'control')
            run('check','check',g,scratch/'control',scratch/'result')
            run('lateral','lateral',g)
    print('OK')
