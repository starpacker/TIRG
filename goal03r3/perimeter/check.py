"""Independent calibration via enumeration, normal displacement and direct Fourier grids."""
from tangent import *
from fractions import Fraction as F
from itertools import product
from math import exp
import scan
from scipy.special import ndtr
def products():
    # The two conditional integrals use independent scalar values of mean 1/2.
    # (Shared initial mean always nonzero. Two surrogate impulses stand for pre and post.)
    p=[F(-1),F(1,2),F(1)]
    weights=[F(1,6),F(1,3),F(1,2)]
    lam=F(49,100)
    def test(t):
        t=F(t)
        w=F(0)
        for i,j in product(range(3),repeat=2):
            z=1+t*p[i]*p[j]
            w+=weights[i]*weights[j]*(1-lam*z)
        assert w==1-lam*(1+t/4)
        return w
    for a in [F(0),F(1,8),F(1)]:
        wt=(1+2*a)/3
        assert test(1)*test(a)**2<=(1-lam*(1+wt/4))**3
        assert float(test(1)*test(a)**2)<exp(-3*float(lam*(1+wt/4)))
    print('exact finite tilted products and two time intervals')
def gaussian():
    # m(X)=|a X|. The exact superlevel ball is a pair of outside intervals.
    from scipy.special import ndtri
    for p,t in product((1e-8,1e-5,.001),(.1,1.,3.,5.)):
        z=-ndtri(p)
        r=-ndtri(p/2)
        speed=1+.75/(38+2.2*(z+1.02*t)**2)
        assert 2*ndtr(-r-t)<ndtr(-z-speed*t)
    print('Gaussian antipodal dilation, 12 levels')
def fourier():
    rng=np.random.Generator(np.random.PCG64DXSM(92560343))
    tmp,fn=force.prepare()
    try:
        x=aux(rng,16)/np.sqrt(q)
        w=force.wave
        g=np.indices((13,)*3).reshape(3,-1).T
        U=np.exp(2j*np.pi/13*(g@w.T))
        X=x@U.T
        assert abs(X.imag).max()<1e-11
        X=X.real
        y4=np.mean(X**4,axis=1)**.25
        D=x*L-(X**3)@U.conj()/(6*len(g))
        m,y=simple(x,fn)
        S=detail(x,fn)
        z=np.sqrt(np.sum(abs(D)**2,axis=1))
        assert abs(m-z).max()<1e-10 and abs(y-y4).max()<1e-10
        err=0
        for j,v in enumerate(X):
            B=U.conj().T@(v[:,None]**2*U)/len(g)
            H=(np.diag(L)-B/2)/np.sqrt(q)
            sigma=np.sqrt(np.linalg.eigvalsh(H.conj().T@H)[-1])
            err=max(err,abs(sigma-S[j]))
            assert sigma<.709+1.447*y[j]**2/2
        assert err<1e-10
        print('independent spatial operator error',err,'drift norm error',abs(m-z).max())
        for t in scan.radii:
            b=aux(rng,len(x))
            b=b/np.sqrt(norm(b))[:,None]/np.sqrt(q)
            assert np.max(simple(x+t*b,fn)[0]*hs-poly(m,y,t,S))<1e-9
        print('static local envelope grid matched',len(x)*len(scan.radii))
    finally:release(tmp,fn)
if __name__=='__main__':
    assert __debug__
    scan.verify()
    products()
    gaussian()
    fourier()
