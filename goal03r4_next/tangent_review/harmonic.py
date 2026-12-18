"""An observable projection stress test with visible high phase.
No assumption that the phase law is the MH dynamics.
"""
import sys
from pathlib import Path
import numpy as np
from scipy.special import ive
from scipy.integrate import quad_vec
from mpmath import iv
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'goal03r3/fiber_gap'))
import verify as fib
def angular(n,r):
    # r is clean amplitude divided by complex-noise RMS amplitude.
    n=abs(n)
    def g(t):
        arg=2*r*t
        a=ive(0,arg)
        c=ive(n,arg)/a
        return 2*t*np.exp(-(t-r)**2)*a*np.array([1.,c,c*c])
    v,_=quad_vec(g,max(0,r-12),r+12,epsabs=1.e-13,epsrel=1.e-13)
    assert abs(v[0]-1)<3.e-13 and v[1]**2<=v[2]+1.e-13
    return v[1:]
def main():
    for h,a in [(10,np.sqrt(.1)),(30,np.sqrt(.2)),(90,2.)]:
        k=((h,h,h,-3*h//2,-3*h//2) if h!=90 else (0,h,-h,0,0))
        eta=.2 if h==90 else .05
        assert sum(k)==0 and k!=k[::-1] and k!=tuple(-i for i in k[::-1])
        w,p=np.prod([angular(n,a/np.sqrt(.000748)) for n in k],axis=0)
        q=eta*eta*p/4
        lower=eta*eta*w*w/4
        assert 0<lower<=q<=eta**2/4
        print(k,'first total degree, angular floor, conditional square, input square',
              sum(map(abs,k)),lower,q,eta**2/4)
        if h!=90:assert lower>(5.e-6 if h==10 else 2.055e-9)
        if h==90:
            a0=fib.angular(90,fib.F(2))
            assert np.isclose(float(a0)**2,w,atol=1e-11,rtol=1e-11)
    fib.test()
    p,e=fib.r(fib.p),fib.r(fib.eta)
    noise=fib.r(fib.nu[0])
    err=2*iv.exp(-iv.mpf('1.7')**2/noise)
    rare=iv.exp(-iv.mpf('.18')/noise)
    u=iv.mpf('1.031')*fib.r(fib.ma_hi)**2/fib.r(fib.va_lo)
    l=(p*(e*a0**2/4-err))**2/(p/4+rare)
    worst=(iv.sqrt(l)-iv.sqrt(u))**2/4
    assert l>u and worst>iv.mpf('1e-7')
    print('fiber obstruction to a common midpoint observable approximation',float(worst.a))
if __name__=='__main__':
    assert __debug__
    main()
