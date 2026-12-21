"""A2 time / occupancy replay. The large work folder is optional."""
import json,sys,os,tempfile,subprocess
from pathlib import Path
import numpy as np
assert __debug__
here=Path(__file__).resolve().parent
def compare(x,y):
    if isinstance(y,dict):
        assert x.keys()==y.keys()
        for k,v in y.items():compare(x[k],v)
    elif isinstance(y,list) and y and isinstance(y[0],dict):
        for a,b in zip(x,y,strict=True):compare(a,b)
    else:np.testing.assert_allclose(x,y,rtol=3e-6,atol=5e-11)
def read(s):return json.loads((here/(s+'.json')).read_bytes())
def check(s,*args):
    data=json.loads(subprocess.check_output([sys.executable,'-B','-X','utf8',str(here/(s+'.py')),*args]))
    compare(data,read(s))
    print(s,'OK',flush=True)
def work(p):
    for name in ('signed','back','occ_low','tilt'):check(name,p)
if __name__=='__main__':
    os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    if '--full'in sys.argv:
        sys.path.insert(0,str(here.parent/'density_lag_two'))
        import verify
        with tempfile.TemporaryDirectory(prefix='tirg-occupancy-')as folder:
            verify.replay(Path(folder))
            work(Path(folder))
    elif '--work'in sys.argv:work(Path(sys.argv[sys.argv.index('--work')+1]))
    if '--full'in sys.argv or '--algebra'in sys.argv:check('audit')
    check('move')
    check('higher')
    a,b=read('move'),read('higher')
    assert len(a['rows'])==len(b['rows'])==33
    for t,z in b['rows'].items():assert np.all(np.array(z)<=a['rows'][t])
    assert all(u['relative']<1e-10 for u in read('audit'))
    print('Floating replay only')
