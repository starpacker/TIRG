"""Reprice saved order-six terms. Full mode uses fresh temporary files and no large table in RAM twice."""
import argparse,subprocess,tempfile,sys,os,json
from pathlib import Path
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
import numpy as np
own=Path(__file__).resolve().parent
def run(script,*args):
    subprocess.run([sys.executable,'-B','-X','utf8',str(own/(script+'.py')),*map(str,args)],check=True)
def check(w):
    from price import make
    A=make(w)
    B=json.loads((own/'checked.json').read_bytes())
    for s in 'ad':
        r,t=A['rows'][s],B['rows'][s]
        for label in ('low','middle','high'):
            for k,x in r[label].items():
                if k=='gram':
                    for j,g in x.items():np.testing.assert_allclose(g,t[label][k][j],rtol=2.e-6,atol=1e-13)
                else:np.testing.assert_allclose(x,t[label][k],rtol=2.e-6,atol=1e-13)
        np.testing.assert_allclose(r['meta']['diag'],t['meta']['diag'],rtol=1.e-6,atol=1e-13)
        assert r['meta']['rows']==t['meta']['rows']
    for k in B['budgets']:np.testing.assert_allclose(A['budgets'][k]['matrix'],B['budgets'][k]['matrix'],rtol=2e-6,atol=1e-12)
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--algebra',action='store_true')
    p.add_argument('--full',action='store_true')
    p.add_argument('--work',type=Path)
    p.add_argument('--five',type=Path)
    a=p.parse_args()
    run('price')
    if a.algebra or a.full:
        run('audit_middle')
        run('audit_high')
        from size import sizing
        assert sizing()==json.loads((own/'size.json').read_bytes())
    if a.work is not None:check(a.work)
    if a.full:
        with tempfile.TemporaryDirectory(prefix='tirg-fullone-')as p:
            w=Path(p)
            if a.five is None:
                five=w/'five';five.mkdir()
                run('../density_lag_onefive/input5',five,5)
            else:five=a.five
            run('input6',w)
            run('merge',w)
            for name in ('low6','high','middle'):run(name,w,five)
            check(w)
    print('A1 through m=6, floating checks OK')
if __name__=='__main__':main()
