"""Compare archived prices; --full rebuilds the two-early branch from the pre-D3 cache."""
from pathlib import Path
import os,json,sys,subprocess,tempfile
import numpy as np
assert __debug__
here=Path(__file__).resolve().parent
def compare(x,y):
    if isinstance(y,dict):
        assert x.keys()==y.keys()
        for k,v in y.items():compare(x[k],v)
    elif isinstance(y,(list,int,float)):
        try:np.testing.assert_allclose(x,y,rtol=1e-7,atol=2e-12)
        except (TypeError,ValueError):assert x==y
    else:assert x==y
def run(script,*args):
    return subprocess.check_output([sys.executable,'-B','-X','utf8',str(here/(script+'.py')),*args])
def check(script,name,*args):
    compare(json.loads(run(script,*args)),json.loads((here/(name+'.json')).read_bytes()))
    print(script,'OK',flush=True)
def replay(p):
    run('pair',p)
    check('through','through',p)
    check('rough','rough',p)
    run('rank6',p)
    run('project6',p)
    run('exchange',p)
    want=json.loads((here/'six.json').read_bytes())
    for key in want:compare(json.loads((p/(key+'.json')).read_bytes()),want[key])
    print('six OK',flush=True)
    check('angular2','angular2',p)
def audit():
    B=json.loads((here/'six.json').read_bytes())
    for s in ['ac','da','dd','dc']:
        G=B['norm6_'+s]
        V=np.array(G['gram'])
        assert np.linalg.eigvalsh(V).min()>-1e-13
        np.testing.assert_allclose(np.diag(V),np.sum(G['by_frequency'],axis=0),rtol=2.e-10,atol=1.e-20)
        np.testing.assert_allclose(np.diag(V),np.array(G['time'])**2,rtol=2.e-10,atol=1.e-20)
        assert B['x6_'+s]['out']==G['info']['union']
        assert B['merged6_'+s]['residual_norm']<2e-8
    check('through','through')
    check('pricing','prices')
if __name__=='__main__':
    os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    audit()
    if '--algebra'in sys.argv or '--full'in sys.argv:check('independent','independent')
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-pair-replay-')as w:replay(Path(w))
