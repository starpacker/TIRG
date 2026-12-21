"""Independent moment, quadrature and upper-price checks. No external writes by default."""
import os,sys,subprocess,tempfile
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from beta3 import *
import beta_move
from lowprice import moving
pweight.drift=fockbound.drift
def quad(cells,d):
    x,w=np.polynomial.legendre.leggauss(52)
    x=(x+1)/2;w=w/2
    shape=np.stack([comb(d,j)*x**j*(1-x)**(d-j)for j in range(d+1)])
    weights=(d+1)*shape*w
    np.testing.assert_allclose(weights.sum(axis=1),1.,rtol=5e-13)
    location=(np.arange(cells)[:,None]+x)/cells
    for k in range(4):
        T=f.h*(k+location)
        for b in (0.,42.32,145.8):
            for n in range(5):
                truth=((T**n*np.exp(T*b))@weights.T).ravel()
                val=moment(cells,d,k,n,b)
                np.testing.assert_allclose(val,truth,rtol=8.e-13)
                assert np.all(val>=truth*(1.-8e-13))
                np.testing.assert_allclose(val,beta_move.moment(cells,d,k,n,b),rtol=1.e-14)
    return location,weights
def recurrence():
    # Compare actual normal-order transfer against direct integration of each positive control.
    d=36;c=1
    pos,weights=quad(c,d)
    E=next(e for e in selected()if code(e)=='ddc')
    source=render(E,c,Time(18))[0]
    checks=[]
    for t in ['dd1c1-1','dd0c1-2','cd0d0-0']:
        i,s,k=key(t.replace('-','/'))
        raw=fields(E,source[t].reshape(-1,18))
        weights0=raw_rows(E,raw,s)
        beta=Beta(i,s,k,weights0[()],weights0,c,d)
        ext=beta_move.Beta(i,s,k,weights0[()],weights0,c,d)
        j=np.arange(0,d+1,6)
        # Copy a fixed control to all independent Gauss points. Integrate it with its own Beta law.
        extra={a:np.repeat(Y[:,j],pos.size,axis=1)for a,Y in weights0.items()}
        point=Weighted(i,s,k,extra[()],extra)
        point.t=f.h*(k+np.tile(pos.ravel(),len(j)))
        point.N=SimpleNamespace(w=weights[j].ravel()/(d+1))
        beta.N=SimpleNamespace(w=np.isin(np.arange(d+1),j)/(d+1))
        ext.N=beta.N
        for p in (2.,2.4,4.):
            for theta in (0.,1.):
                ref=point.raw(p,theta)
                val=beta.raw(p,theta)
                np.testing.assert_allclose(ext.raw(p,theta),val,rtol=3e-13)
                assert ref>0 and val>ref*(1.-2.e-11)
                checks.append(val/ref)
    print('Beta/Gauss ratio',min(checks),max(checks))
def receipt():
    Q=read(root3/'lowprice.json')
    grams=read(root3/'lower.json')
    for e,t in grams.items():
        for M in t['latest'].values():
            assert np.linalg.eigvalsh(M).min()>-1e-16
        for part in t['middle'].values():
            for R in part.values():
                assert np.linalg.eigvalsh(R['gram']).min()>-1e-13
                assert all(0<v<=7*83.974 for v in R['rates'])
    for num in [1,4]:
        for E in selected():nodes(E,num)
        table=read(root3/f'beta{num}.json')
        assert len(table['rows'])==45
        H=aggregate(table['rows'],lambda _:True)
        np.testing.assert_allclose(H['matrix'],table['best']['matrix'],rtol=1.e-12)
        for flag in ('','_g'):
            info=Q[str(num)+flag]
            B=np.array(H['matrix'])
            for item in info['parts'].values():B[:,:3]+=np.asarray(item['matrix'])[:,:3]
            np.testing.assert_allclose(B,info['joint']['matrix'],rtol=1.e-12)
            np.testing.assert_allclose(fees(B)['total'],info['joint']['total'],rtol=1.e-12)
    print(Q['4_g']['joint'])
def run(path):
    subprocess.run([sys.executable,'-B','-X','utf8',str(path)],check=True)
if __name__=='__main__':
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-positive-lag-')as wd:
            os.environ['TIRG_PRE_D3']=wd
            for script in (local/'single.py',local/'budget.py',stage/'pull.py',root3/'lower.py'):run(script)
    if '--full'in sys.argv or '--algebra'in sys.argv:
        for name in ['enclose','beta3','lowprice']:run(root3/(name+'.py'))
    receipt()
    quad(4,36)
    recurrence()
    print('OK')
