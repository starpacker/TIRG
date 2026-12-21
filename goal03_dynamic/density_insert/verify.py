"""Quick internal replay, or rebuild all three directions in fresh scratch."""
from pathlib import Path
import os,sys,json,subprocess,tempfile,numpy as np
base=Path(__file__).resolve().parent
assert __debug__
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def read(k):return json.loads((base/(k+'.json')).read_bytes())
def equal(x,y):
    if isinstance(x,dict):
        assert x.keys()==y.keys()
        for k in x:equal(x[k],y[k])
    elif isinstance(x,str):assert x==y
    elif isinstance(x,list) and x and isinstance(x[0],(str,dict)):
        for a,b in zip(x,y,strict=True):equal(a,b)
    else:np.testing.assert_allclose(x,y,rtol=5e-9,atol=5e-12)
def run(step,key,*args):
    y=subprocess.check_output([sys.executable,'-B','-X','utf8',str(base/(step+'.py')),*args])
    equal(read(key),json.loads(y))
    print(step,key,'OK',flush=True)
def quick():
    ledger=read('energy')
    table=np.zeros(10)
    for m,j,k,p in ledger['table']:
        assert 1<=m<=9 and 2<=j<=m+1 and j<=k<=9*j and k%2==0 and p>=0
        table[m]+=p
    equal(np.sqrt(table),ledger['averaged'])
    vec=sum(np.square(ledger[x])/n for x,n in zip('acd',[6,24,12]))
    equal(vec,table)
    for i in 'acd':
        v=read('actual_'+i)
        for m in range(1,6):equal(v['norm'][str(m)][1],ledger[i][m])
        for b in ['small','pure','pairs']:
            y=read(b+'_'+i)
            if b=='pure':
                p=np.zeros((2,10))
                for r,m,j,k,t in y['bins']:p[r-2,m]+=t
                equal(np.sqrt(p),y['norm'])
            else:
                p=np.zeros(10)
                for m,j,k,t in y['bins']:p[m]+=t
                equal(np.sqrt(p),np.array(y['norm'])[:,2]if b=='pairs'else y['norm'])
        assert len(read(i+'9'))==9
    run('fees','fees')
def replay(w):
    for i in 'adc':
        run('sample',i+'9',i,'9',w)
        run('pure','pure_'+i,i,w)
        run('small','small_'+i,i,w,w/(i+'small'))
        run('pairs','pairs_'+i,i,w)
        run('actual','actual_'+i,i,w,w/(i+'actual'))
    run('energy','energy',w)
    run('remainder','remainder')
if __name__=='__main__':
    quick()
    if '--work'in sys.argv:
        d=Path(sys.argv[sys.argv.index('--work')+1]).resolve()
        run('energy','energy',d)
        run('remainder','remainder')
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-ou-all-')as d:replay(Path(d))
    print('OK')
