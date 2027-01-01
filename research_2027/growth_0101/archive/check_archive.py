"""Validate the cubic features by FFT and the effect of erasing the block."""
import json
from pathlib import Path
import numpy as np
from replay import features, predict

def compare():
    n = np.arange(-3,4)
    keys = np.stack(np.meshgrid(n,n,n,indexing="ij"),axis=-1).reshape(-1,3)
    keys = keys[(keys**2).sum(axis=1)<=9]
    k2=(keys**2).sum(axis=1)
    # Deterministic test coefficients. No original trajectory used.
    z = np.exp(-k2/5+1j*(keys**3@np.array([1.,1.8,2.3])))
    assert np.allclose(z,z[::-1].conj())
    for R in (4,5):
        a = features(z[None,None,:],keys,R)[0,0]
        t = z.copy()
        t[k2<=1] = 1000 + 500j
        assert np.array_equal(a,features(t[None,None,:],keys,R)[0,0])
        t[k2<=1] = 0
        def space(c):
            w = np.zeros((24,24,24),complex)
            w[tuple(keys.T)] = c
            return np.fft.ifftn(w,norm='forward').real
        X = space(t)
        G = sum(space(1j*ki*t/R)**2 for ki in keys.T)
        target = np.vstack((np.zeros((1,3),int),np.eye(3,dtype=int)))
        b = np.stack([np.fft.fftn(f,norm='forward')[tuple(target.T)]
                      for f in [X**2,G,X**3]],axis=-1)
        assert np.allclose(a,b,rtol=1e-11,atol=1e-10)
    w = np.arange(4*17*3,dtype=float).reshape(4,17,3)
    X = np.cos(w*w)
    y = np.sin(w[:,:,0])
    for cx in (False,True):
        if cx:
            X=X+1j*np.sin(w*w)
            y=y+1j*np.cos(w[:,:,2])
        base=predict(X,y)
        for j in range(4):
            yp=y.copy()
            yp[j]+=10
            assert np.array_equal(base[j],predict(X,yp)[j])

def diagnostic():
    rows=json.loads(Path(__file__).with_name('result.json').read_text())['rows']
    assert len(rows)==8
    for beta in (.15625,.234):
        for rate in ('fine','coarse'):
            vals=[r['zero'] for r in sorted(rows,key=lambda r:r['R'])
                  if r['beta']==beta and r['rate']==rate]
            s4,s5=[x['chi']/(1-x['stationary_defect']) for x in vals]
            raw=vals[1]['chi']/vals[0]['chi']
            load=(1-vals[1]['stationary_defect'])/(1-vals[0]['stationary_defect'])
            assert abs(raw-(s5/s4)*load)<1e-12
            print(beta,rate,"raw ratio %.6f = secant ratio %.6f * balance ratio %.6f"%(raw,s5/s4,load))
    for r in rows:
        for key in ('zero','seven'):
            t=r[key]
            assert np.isclose(np.mean(t['by_chain_explained']),t['explained'])
            assert np.isclose(t['explained']+t['risk'],t['chi'])
            assert np.isclose(t['chi_per_real'][0]+2*sum(t['chi_per_real'][1:]),t['chi'])
if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions")
    compare()
    diagnostic()
    print("PASS: erasure, FFT, fold isolation, conjugate normalization, balance factorization")
