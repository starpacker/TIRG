"""Read saved energies or regenerate the fixed time grid from raw pre-D3 rows."""
from pathlib import Path
import os,subprocess,sys,json,tempfile
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from gram import *
def run(program,*args):
    subprocess.run([sys.executable,'-B','-X','utf8',str(dest/(program+'.py')),*map(str,args)],check=True)
def check(data):
    for s,R in data['rows'].items():
        A,B,C=map(lambda k:np.array(R[k]),('new','old','joint'))
        p={k:np.sum(x,axis=0)for k,x in R['gram'].items()}
        assert (p['632']**2<=p['622']*p['633']*(1+1e-9)).all()
        np.testing.assert_allclose(A[6],p['622'])
        np.testing.assert_allclose(A[7],p['733'])
        np.testing.assert_allclose(B[6],p['633'],rtol=1e-8,atol=1e-13)
        np.testing.assert_allclose(C[6],p['633']+p['622']+2*p['632'])
        np.testing.assert_allclose(C[7],p['733'])
        assert np.max(abs(C-A-B)-2*np.sqrt(A*B))<1e-12
        seed=json.loads((top/'dynamic.json').read_bytes())['rows'][s]
        np.testing.assert_allclose(B[:7],np.array(seed['kernel'])[:,:30])
    r=cost(data['rows'])
    for t,b in r.items():
        old=data['budgets'][t]
        for k in ('matrix','fees','total'):np.testing.assert_allclose(b[k],old[k],rtol=1e-8,atol=1e-12)
        print(t,old['total'])
def check_full(basepath,data):
    for s in 'ad':
        check=combine(s,basepath)
        expected=data['rows'][s]
        for k in ('count','edges','sources'):assert check[k]==expected[k],(s,k)
        for k in ('old','new','joint','integral'):
            np.testing.assert_allclose(check[k],expected[k],atol=1e-12,rtol=1e-7)
        for k in check['gram']:np.testing.assert_allclose(check['gram'][k],expected['gram'][k],atol=1e-12,rtol=1e-7)
if __name__=='__main__':
    data=json.loads((dest/'checked.json').read_bytes())
    check(data)
    if '--algebra'in sys.argv or '--full'in sys.argv:run('test_gram')
    if '--work'in sys.argv:check_full(Path(sys.argv[sys.argv.index('--work')+1]),data)
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-onefive-')as w:
            run('input5',w,4)
            run('input5',w,5)
            run('low',w)
            run('gram',w)
            check_full(Path(w),data)
    print('OK floating only')
