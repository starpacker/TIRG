"""Calibration on a 30-real-dimensional Gaussian and two high harmonics."""
import json,math,sys,subprocess
from duplex import np,home,old,coeff,mp
from scipy.integrate import quad
from scipy.special import ndtr
from mpmath import iv
def gauss():
    # Exactly correlated, noisy, five-frame family. Each whitened row is a
    # scalar multiple of the same profile, reversed to its negative.
    t=np.arange(5)
    C=.87**np.abs(t[:,None]-t)+.03*np.eye(5)
    C=np.kron(C,np.eye(6))
    w=np.kron(np.array([1.,-2,0,2,-1]),np.arange(1.,7.))
    unit=w/np.sqrt(w@np.linalg.solve(C,w))
    inv=np.linalg.inv(C)
    for a in [0.,1e-8,1e-5,.005,.12,1.8]:
        v=unit*math.sqrt(a)
        rev=np.arange(30).reshape(5,6)[::-1].ravel()
        assert np.all(v[rev]==-v) and np.array_equal(C[rev][:,rev],C)
        exact=.5*(v-v[rev])@inv@(v-v[rev])
        assert abs(2*a-exact)<4e-15
        if not a:continue
        def mean(f):
            return quad(lambda z:math.exp(-z*z/2)/math.sqrt(2*math.pi)*f(a+math.sqrt(a)*z),
                        -16,16,epsabs=5e-17,epsrel=2e-13,limit=500)[0]
        u=lambda t:.25*math.tanh(4*t)
        Q=mean(lambda t:math.tanh(t)**2)
        j=mean(lambda t:2*u(t)*math.tanh(t)-u(t)**2)
        res=mean(lambda t:(math.tanh(t)-u(t))**2)
        tangent=mean(lambda t:2*u(t)*math.atanh(u(t))+2*(math.atanh(u(t))+u(t)/(1-u(t)**2))*(math.tanh(t)-u(t)))
        assert abs(Q-j-res)<5e-16
        for c in (2,3,122):
            def call(s):
                return ndtr((2*a-s)/(2*math.sqrt(a)))-math.exp(s)*ndtr((-2*a-s)/(2*math.sqrt(a)))
            tail=quad(lambda s:(1+math.exp(-s))*call(s),c,140,epsabs=1e-16)[0]
            C0=float(coeff(mp.mpf('.25'),mp.mpf(c))[0])
            cap=mean(lambda t: 2*t*math.tanh(t) if 2*abs(t)<c else (c+math.sinh(c))*abs(math.tanh(t))+1-math.cosh(c))
            assert abs(cap+tail-exact)<1e-11
            assert max(2*j,tangent)-1e-12<=cap<=tangent+C0*res+1e-12
            if c==2:print('gaussian I, V2, literal tail, Q, E, T+C E',exact,cap,tail,Q,res,tangent+C0*res)
def pressure():
    iv.dps=36
    R=iv.mpf
    for h,amp in ((10,'.1'),(30,'.2')):
        t=R(amp)/R('.000748')
        def atten(n):
            x=iv.exp(-t)*t**(R(n)/2)*iv.gamma(1+R(n)/2)/math.factorial(n)
            a=x
            for j in range(750):
                x*=t*(j+1+R(n)/2)/((j+1)*(j+n+1))
                a+=x
            return a.a
        # Q equals the residual when the invisible harmonic is discarded.
        q=(R('.05')*atten(h)**3*atten(3*h//2)**2)**2/4
        assert q>R('5e-6' if h==10 else '2.055e-9')
        print('degree below, Q floor discarded, KL floor',6*h,float(q.a),float(2*q.a))
    sys.path.insert(0,str(old/'fiber_gap'))
    import verify as v
    assert v.__file__==str(old/'fiber_gap/verify.py')
    v.test()
    p,eta=v.r(v.p),v.r(v.eta)
    b=2*iv.exp(-R('1.7')**2/v.r(v.nu[0]))
    d=iv.exp(-R('.18')/v.r(v.nu[0]))
    omega=v.angular(90,v.F(2))
    # Even if we output the midpoint density of the two laws, the untilted
    # direction is not uniformly accurate. Norm reverse-triangle in common m.
    tilted=(p*(eta*omega**2/4-b))**2/(p/4+d)
    base=R('1.031')*v.r(v.ma_hi)**2/v.r(v.va_lo)
    e=(iv.sqrt(tilted)-iv.sqrt(base))**2/4
    assert e>R('1e-7') and tilted>base
    print('same m, best simultaneous worst E floor',e.a)
def budgets():
    ini=json.loads((home/'baseline.json').read_text(encoding='utf8'))
    for goal in (10,3,1,.38):
        # Required if tangent lower = old L and each log width is goal/3.
        C=coeff(mp.mpf('.25'),mp.mpf(122))[0]
        print('diagnostic W, E allowances A B for T=L',goal,
             *[mp.nstr(mp.mpf(ini['inherited_J_only'][h][0])*mp.expm1(mp.mpf(str(goal))/3)/C,12) for h in 'AB'])
if __name__=='__main__':
    assert __debug__
    gauss()
    pressure()
    budgets()
