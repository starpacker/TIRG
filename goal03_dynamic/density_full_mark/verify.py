"""Independent diagonal identities and optional reconstruction of the marked derivative."""
import json,math,sys,subprocess,tempfile,os
from pathlib import Path
import numpy as np
assert __debug__
here=Path(__file__).resolve().parent
def read(name):return json.loads((here/(name+'.json')).read_bytes())
def compare(a,b):
    if type(a)==dict:
        assert a.keys()==b.keys()
        for k in a:compare(a[k],b[k])
    elif isinstance(a,str) or (isinstance(a,list) and a and isinstance(a[0],str)):assert a==b
    else:np.testing.assert_allclose(a,b,rtol=5e-10,atol=1e-11)
def run(f,ref,*a):
    blob=subprocess.check_output([sys.executable,'-B','-X','utf8',str(here/(f+'.py')),*a])
    compare(read(ref),json.loads(blob))
def screen():
    z=read('gradient')
    t=read('combine')
    assert z['orders'][1:]==t['rows'][1:]
    m=read('correlation')
    compare(t,{k:v for k,v in m.items()if k!='moment'})
    x=np.array(z['terms'])
    np.testing.assert_allclose(x[1:,0],np.square(t['norm'][0]),rtol=1e-9)
    np.testing.assert_allclose(x[1:,2],np.square(t['norm'][1]),rtol=1e-9)
    np.testing.assert_allclose(x[:,5],x[:,8]+x[:,9],rtol=1e-9)
    np.testing.assert_allclose(x[:,5],x[:,1]+x[:,6]+2*x[:,7],rtol=1e-9)
    y=read('raised')
    np.testing.assert_allclose(y['rows'],np.square(y['norms']).transpose(1,0,2))
    np.testing.assert_allclose(np.array(y['rows'])[:,:,0],x[4:,[5,6,1,3]],rtol=1e-9)
    a=x[6:].sum(axis=0)
    print(np.sqrt(a[[1,6,3,5,8,9]]),a[7]/math.sqrt(a[1]*a[6]))
if __name__=='__main__':
    os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    screen()
    if '--work'in sys.argv:
        d=Path(sys.argv[sys.argv.index('--work')+1]).resolve()
        run('combine','combine')
        run('combine','correlation',d)
        with tempfile.TemporaryDirectory(prefix='tirg-mark-') as t:
            src=Path(t)/'marked'
            run('gradient','gradient',d,src)
            run('raise_price','raised',src)
        if '--single'in sys.argv:run('norm','d','23','d')
    print('OK')
