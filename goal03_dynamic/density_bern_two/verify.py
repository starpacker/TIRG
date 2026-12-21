from reprice import *
import subprocess
from tempfile import TemporaryDirectory
from numpy.polynomial.legendre import leggauss
def test():
    D=load(home/'forms.npz')
    assert len(D)==990
    old=json.loads((home/'screen.json').read_bytes())
    for n in (1,4,12):
        # Direct reconstruction of every polynomial of degree <10 at extra Gauss nodes.
        z,w=leggauss(23);x=(z+1)/2
        B=np.column_stack([comb(9,k)*x**k*(1-x)**(9-k)for k in range(10)])
        Z=B@controls(n).reshape(-1,10,10)
        for j in range(10):
            np.testing.assert_allclose(Z@(f.Nodes(10).u**j),((np.arange(n)[:,None]+x)/n)**j,rtol=1e-11,atol=1e-12)
    bad=0.
    for g in D.values():
        bad=max(bad,-np.linalg.eigvalsh(g).min())
        assert np.max(abs(g-g.transpose(0,2,1)))<3e-12
    assert bad<3.e-11
    print('PSD roundoff screen',bad,flush=True)
    for n in ((0,1,4,12)if '--all'in sys.argv else (4,)):
        s=evaluate(D,n)
        assert len(s['rows'])==33
        for k,t in s['rows'].items():np.testing.assert_allclose(t,old[str(n)]['rows'][k],rtol=1e-8,atol=1e-12)
    if '--work'in sys.argv:
        with TemporaryDirectory()as td:
            path=Path(td)/'rebuilt.npz'
            subprocess.run([sys.executable,'-B','-X','utf8',str(home/'gram.py'),sys.argv[sys.argv.index('--work')+1],str(path)],check=True)
            W=load(path)
            assert W.keys()==D.keys()
            for k,g in D.items():np.testing.assert_allclose(W[k],g,rtol=2e-6,atol=5e-11)
    print('A2 OK')
if __name__=='__main__':test()
