"""Training archive and synthetic checks only."""
from pathlib import Path
import sys,json
import test3 as m
import numpy as np
from scipy.special import roots_jacobi

def check():
    rng=np.random.default_rng(43)
    for i in range(80):
        b=rng.integers(0,2,1003).astype(bool)
        z=m.pack(b)
        k=i+1
        for g in (0,1):
            a,c,d,e=b[:-2*k-g],b[k:-k-g],b[k+g:-k],b[2*k+g:]
            w=np.bincount((~a).astype(int)[c&d]+(~e).astype(int)[c&d],minlength=3)
            assert list(m.counts(z,len(b),k,g))==w.tolist()
        f=np.bincount(b[:-2*k]*4+b[k:-k]*2+b[2*k:],minlength=8)
        assert m.words(z,len(b),k)==f.tolist()
    # Independent tensor quadrature. Weights on [0,1] proportional to (1-x)^u.
    def nodes(u):
        x,w=roots_jacobi(64,u,0)
        return (x+1)/2,w*2**(-u-1)
    for i in range(100):
        d=int(rng.integers(1,15))
        a,c,b=map(int,rng.integers(0,30,3))
        x,w=nodes(a/d)
        y,v=nodes(b/d)
        val=np.log((w*(1+x)**(a/d))@((1+np.outer(x,y))**(c/d))@(v*(1+y)**(b/d)))
        lo=m.logmix((a,c,b),d)
        assert lo<=val+1e-10 and val-lo<np.log(2)+1e-10 and val<=m.sup((a,c,b),d)+1e-10
        if c%d==0:assert abs(val-lo)<1e-10
    print('PASS 80 bitwise cases and 100 quadrature checks')
    for period in (25,50,100):
        t=(np.arange(100000)+.37)/period
        v=m.scan(m.mask(t),range(1,30))
        assert v['best']['score']>50
        print('rotor',period,v['best']['k'],round(v['best']['score'],4))
def old():
    base=Path(__file__).resolve().parents[1]/'experimental_test'
    sys.path.insert(0,str(base))
    import motor_reader
    motors=motor_reader.load_motor(base/'data/file2000res.npy.7z')
    rows={}
    for key in (20,29):
        x,y,rate=motors[key]
        x,y=[v-round(100*float(v.mean()))/100 for v in (x,y)]
        b=m.mask(np.arctan2(y,x)/(2*np.pi))
        r=m.scan(b,range(1,201))
        print(key,r['best']['k'],r['best']['score'],r['best']['pair_cap'],r['legacy_best']['legacy'])
        rows[str(key)]=r
    Path('training.json').write_text(json.dumps(rows,indent=2)+'\n')

if __name__=='__main__':
    check()
    if '--train' in sys.argv:old()
