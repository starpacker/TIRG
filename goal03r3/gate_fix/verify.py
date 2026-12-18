"""Audit of the 16-step gate invoice. Read only with products.csv in place.
Use --products to recompute all paired scores before the final assertion.
chain.py, centers.py, low.py and lines.py use separate interpreters.
"""
from pathlib import Path
import sys,runpy
here=Path(__file__).resolve().parent
from price import run,price,p
import weight,action,heat
from mpmath import iv
import endpoint
def balls():
    X=p.cover.data()
    assert X.shape==(12,393216)
    assert X[4].max()<=15 and X[1].max()**4<=525 and X[7].max()<=125 and X[10].max()<=650
    from scipy.special import ndtr,ndtri
    import numpy as np
    for a,h in zip((15,18,21,25,30,40,50,65,85,110,150,200),(45,65,80,100,130,200,300,300,300,300,300,300)):
        M,t,_=p.cover.compute(X,h/100)
        M=M*1.105
        assert np.min(M)>0
        def D(u):return ndtr(ndtri(np.minimum(1.,u))+t)
        peak=np.max(2*1.47*(D(M)+D(M/(2*1.47))))
        print('ball level, radius, peak',a,h,peak)
        assert peak+.00005<a/100
def verify():
    assert __debug__
    assert (here/'products.csv').is_file()
    endpoint.checked()
    action.partition()
    action.rigorous()
    runpy.run_path(str(here.parents[1]/'research095/check.py'))
    iv.dps=45
    R=iv.mpf
    # Recheck only the *pointwise* prefix hypotheses. This includes an
    # unused diagnostic with the smaller, retired statistical budget.
    print('legacy diagnostics, mathematical checks only')
    p.choose()
    balls()
    if '--products' in sys.argv:run()
    print('corrected prices')
    weight.risk()
    print('partition lower, weight, tail',weight.normalizer().a,*weight.correction())
    assert price()<R('.000030919527')
    assert weight.saturation()<R('.000001276973')
    assert heat.verify()<R('.000581498')
if __name__=='__main__':verify()
