"""A camera-only counterexample, never used to price the MH law. No sampling."""
from cells import F,c,noise,pulses,marker,nu,prod
from mpmath import iv
from math import factorial
iv.dps=45
R=iv.mpf
def r(q):
    if isinstance(q,F):return R(q.numerator)/q.denominator
    return R(q)
p=F('.001')
eta=F('.2')
a_lo,a_hi=F('.055'),F('.08')
s_lo,s_hi=F('.11'),F('.19')
ma_hi,mb_hi=F('.00001281'),F('.0000123')
va_lo,va_hi=F('.00349'),F('.00557')
vb_lo,vb_hi=F('.00000090'),F('.00000631')
tiny=F('1e-10')
def angular(n,radius):
    # Positive-term lower bound. Extra independent noise can always make the first variance .000748.
    assert n%2==0
    x=r(radius)**2/r(nu[0])
    u=n//2
    a=iv.exp(-x)*x**u*factorial(u)/factorial(n)
    z=a
    for j in range(int(float(x.b)+22*float(iv.sqrt(x).b)+500)):
        a*=x*(j+u+1)/((j+1)*(j+n+1))
        z+=a
    return z.a
def f(z):return z*iv.log((1+z)/(1-z))
def test(n=90,radius=F(2),extra=F(0)):
    assert 0<=extra<=F('1e-100')
    assert radius>=F('.8') and radius<=2
    assert F('.283')**2>a_hi
    assert F('.2')+F('.283')<1 and 2*sum(map(abs,c))*F('.483')**3<F('.48')
    # Loss of the conditional real mean from clipping. The power difference is 1-Lipschitz per endpoint.
    pa=2*iv.exp(-1/r(nu[0]))
    pb=15*iv.exp(-R('.04')/r(nu[0]))
    assert iv.sqrt(pa)<r(tiny) and iv.sqrt(pb)<r(tiny)
    # Suppose target moments fall in the stated rectangle. Cross both second moments by continuity.
    n0=nu[0]
    va0=2*n0**2
    va=lambda a:a*a+2*n0*a+va0
    assert va(a_lo)<va_lo and (1-p)*(a_hi-tiny)**2>va_hi
    assert va(a_hi)<1
    # With either sign of the high pulse and either A endpoint, nonzero real clean mean is the same up to sign.
    for u in (-1,1):
        for v in (-1,1):
            z=pulses(F('.283'),s_lo,u,v)
            assert noise(z,False)[0]==v*F('.46')*s_lo**3
    def rel(s):return F('.46')*s**3
    vm=noise(marker(radius))[1]+extra*F('.48')**2
    nlo=noise(pulses(F('.283'),s_lo,1,1))[1]
    nhi=noise(pulses(F('.283'),s_hi,1,1))[1]
    assert rel(s_hi)**2+nhi<1
    assert (1-p)*(rel(s_lo)**2+nlo)+p*vm<vb_lo
    assert (1-p)*(rel(s_hi)-tiny)**2>vb_hi
    ratios=[]
    seed=[]
    for lo,z,fac,tail,h in ((a_lo,ma_hi,2*n0/a_lo+va0/a_lo**2,va0,'A'),
                             (rel(s_lo),mb_hi,nlo/rel(s_lo)**2,vm,'B')):
        # Noise ratios decrease with pulse amplitude. The mixture pays p*tail separately.
        theta=z/((1-p)*(lo-tiny))
        assert theta<F('.021')
        C=(1+fac+p/(1-p)*tail/lo**2)/(1-p)/(1-tiny/lo)**2/(1-theta**2)
        ratios.append(C)
        print(h,'theta upper, information factor',float(theta),float(C))
    ca,cb=ratios
    assert ca<F('1.031') and cb<F('1.091')
    ua=ca*2*ma_hi**2/va_lo
    lb=F('.0000211')
    assert 2*F('8.16126e-6')**2/vb_hi>=lb
    # With any lower positive mean, profile a separate lower bound on I_B if needed.
    upper_tag=p*eta**2/(2*(1-eta**2))
    omega=angular(n,radius)
    err=2*iv.exp(-(r(radius)-R('.3'))**2/r(n0))
    rare=iv.exp(-R('.18')/r(n0))
    y=r(eta)*omega**2/4-err-2*r(extra)
    assert y>0
    la=2*(r(p)*y)**2/(r(p)/4+rare)
    log_a=iv.log(la/r(ua))
    ratio=r(cb+(ua+upper_tag)/lb)
    dr=log_a-2*iv.log(ratio)
    print('mode, amplitude, degree, angular attenuation lower',n,radius,2*n-1,float(omega))
    print('A upper (untilted), lower (tilted), B ratio upper',float(ua),float(la.a),float(ratio.b))
    print('natural log gaps in A and R lower',float(log_a.a),float(dr.a))
    assert dr>R('2.9483' if n==28 else '2.35')
if __name__=='__main__':
    assert __debug__
    test()
    test(28,F('.8'))
