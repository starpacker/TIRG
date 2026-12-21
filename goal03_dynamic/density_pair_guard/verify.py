"""Checks staged A2 receipts. Use --work to recalculate all large contractions."""
import json,sys,subprocess
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
def run(k,*args):
    return subprocess.check_output([sys.executable,'-B','-X','utf8',str(here/(k+'.py')),*args])
def load(k):return json.loads((here/(k+'.json')).read_bytes())
def compare(x,y):
    if isinstance(x,dict):
        assert x.keys()==y.keys()
        for k,v in x.items():compare(v,y[k])
    elif isinstance(x,list)and x and isinstance(x[0],str):assert x==y
    elif isinstance(x,(str,int)):assert x==y
    else:np.testing.assert_allclose(x,y,rtol=1e-10,atol=1e-17)
def check():
    assert __debug__
    print(run('low').decode(),end='',flush=True)
    for name in ['direct','terminal']:
        assert json.loads(run(name))==load(name)
        print(name,load(name)['total'],flush=True)
    compare(json.loads(run('price')),load('checked'))
    if '--work'in sys.argv:
        work=sys.argv[1+sys.argv.index('--work')]
        for name in ['columns','project']:compare(json.loads(run(name,work)),load(name))
    print('A2 OK')
if __name__=='__main__':check()
