"""Offline receipts, optional independent algebra or private full rebuild."""
import os,sys,tempfile,subprocess
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from inverse import *
def job(path,*args):
    subprocess.run([sys.executable,'-B','-X','utf8',str(path),*args],check=True)
def read(name):return json.loads((site0/(name+'.json')).read_bytes())
def check():
    ordered()
    data=read('dual')
    N=Time(18)
    for E in selected():
        s=code(E)
        proj=projection(E,N,data['betas'],data['features'][s])
        for m,M in proj['gram'].items():
            np.testing.assert_allclose(M,data['prices'][s]['gram'][str(m)],rtol=3e-7,atol=2e-22)
        W=N.assignment(E)
        def inspect(J):
            return sum(np.sqrt(np.maximum(0,np.einsum('ti,ij,tj->t',T,J,T)))@f.Nodes(10).w for T in W.values())
        for n in ([6,7]if s=='ddc'else[6]):
            source=read(s+str(n))
            assert source['stats'][0]==source['stats'][2]
            np.testing.assert_allclose(inspect(source['input']),source['scale'],rtol=3e-7)
            for ab,J in source['matrices'].items():
                np.testing.assert_allclose(inspect(J),source['price'][ab],rtol=3e-7)
    for name in ['floor','laguerre','inverse2','inverse4']:
        data=read(name)
        for k in ('direct','movement'):
            if k in data:np.testing.assert_allclose(fees(data[k]['matrix'])['fees'],data[k]['fees'],rtol=1e-11)
    print(read('floor')['direct']['total'],read('inverse4')['movement']['total'])
if __name__=='__main__':
    check()
    if '--algebra'in sys.argv or '--full'in sys.argv:
        for k in ('audit','floor','laguerre','inverse'):job(site0/(k+'.py'))
        job(site0/'inverse.py','--four')
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-explicit-')as wd:
            os.environ['TIRG_PRE_D3']=wd
            job(local/'single.py')
            for k in ('exact','dual'):job(site0/(k+'.py'))
    print('OK')
