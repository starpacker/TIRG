"""Independent controls for the *nonlinear* lattice formula, no trajectories."""
from outer import quadrature,transfer
from finite import wing
from stress import phase
from mpmath import iv
from fractions import Fraction as F
import numpy as np
iv.dps=88
R,exp,sqrt,log=iv.mpf,iv.exp,iv.sqrt,iv.log
def rat(f):return R(f.numerator)/f.denominator
def rev(a):return a.transpose(0,2,1)
def val(m,z,tau):
    # Two factors avoid forming 1-c when tau is tiny.
    a=(1-tau)/(1+tau)
    return a*z*log(((m+z)+tau*(m-z))/((m-z)+tau*(m+z)))
def finite(arm,g):
    # Reuse direct integer checks of the physical sign algebra and branch structure.
    a=wing(arm,g,1)
    b=rev(a)
    Z=4*(408**2)**48*6*(408**2)**64*10*24**4*15**4
    assert 0<sum(a.flat)<Z
    tau=exp(-R(8))
    H=R('.03')
    T=V=A=I=R(0)
    l=u=R(0)
    for p,q in zip(a.flat,b.flat):
        x=rat(F(p,Z));y=rat(F(q,Z))
        s=log(x/y)
        if s>H:s=H;A+=x-exp(H)*y
        if s<-H:s=-H
        V+=x*s-y*(exp(s)-1)
        f=(x+tau*y)/(1+tau)
        t=(y+tau*x)/(1+tau)
        I+=f*log(f/t)
        m,z=(x+y)/2,abs(x-y)/2
        if p==q:z=R(0)
        T+=val(m,z,tau)
        # Test interval pricing with genuinely loose intervals.
        upz=z+m/50
        if upz>m:upz=m
        l+=val(m*R('1.01'),z*R('.99'),tau)
        u+=val(max(m*R('.98'),upz),upz,tau)
    assert A>0 and abs(T-I)<R('1e-82') and l<T<u
    a,b=transfer(H,8,A)
    assert T-a<V<T+b
    print('finite clipped, soft, tail, box',*[float(w.b) for w in (V,T,A,l,u)])
def gaussian():
    # 5 independent observations with endpoint means +/-r. Reduce a Cartesian
    # lattice exactly by the endpoint difference; the Gaussian sum over their
    # common offset has only two possible shifts, both bounded by Poisson.
    h=R('.009')
    r=R('.75')
    tau=exp(-R(161))
    a=(1-tau)/(1+tau)
    J=4*r*r
    U=J
    L=J-tau*(2*J+exp(2*J))
    # k and -k combined. Positive numerator d*s, no large cancellation.
    T=R(0)
    N=2400
    for k in range(1,N+1):
        x=k*h
        u=exp(-(x-2*r)**2/4)
        v=exp(-(x+2*r)**2/4)
        T+=a*(u-v)*log((u+tau*v)/(v+tau*u))
    T*=h/(2*sqrt(iv.pi))
    # 3 untouched axes, plus the shared offset j+k/2, gives these factors.
    assert 2*exp(-iv.pi**2/h**2)/(1-exp(-3*iv.pi**2/h**2))<R('1e-85')
    # Sum x>N*h <= integral, erfc(z)<=exp(-z²), log ratio <=161.
    tail=161*exp(-(N*h-2*r)**2/4)
    assert tail<R('1e-41') and abs(T-J)<R('1e-40')
    q,_=quadrature(24,h,161,5)
    assert T*(1-R('1e-85'))**4>U-q
    assert (T+tail)*(1+R('1e-85'))**4<L+q
    print('Gaussian KL, reduced lattice, tail, alias cap',*[float(x.b) for x in (J,T,tail,q)])
def harmonics():
    tau=exp(-R(161))
    c=(1-tau)/(1+tau)
    # Use dimensions and calibrated readout of the full camera.
    h=R('.009')
    q,s=quadrature(24,h,161,30)
    # Box calibrated for all clean amplitudes <=2 plus raised-radius exception.
    # At least 56 in exponent of a unit complex tail; same Gaussian proof as outer.
    tail=161*s**30*(R('1e-100')+15*56*exp(-R(55)))
    assert tail<R('2e-19')
    v=R('.000748')
    t=R('.2')/v
    mu=R('.05')*phase(30,t)**3*phase(45,t)**2/4
    # Untilted is reversible. Uniform phase gives E W^2=1/4 by reversal.
    gap=8*(c*mu)**2-q-tail
    assert gap>R('3.69e-9')
    print('phase: strict lattice sum gap',float(gap.a))
    for n,r in [(90,R(2)),(28,R('.8'))]:
        sig=phase(n,r*r/v)
        mu=R('.001')*(R('.2')*sig**2/4-2*exp(-(r-R('.3'))**2/v)-2*R('1e-100'))
        var=R('.001')/4+exp(-R('.18')/v)
        low=2*(c*mu)**2/var-q-tail
        high=R('9.673e-8')+q+tail
        assert low-high>R('4.29e-6')
        print('fiber',n,'tilted A lower, baseline A upper, gap',float(low.a),float(high.b),float((low-high).a))
if __name__=='__main__':
    assert __debug__
    for arm in 'AB':finite(arm,1)
    gaussian()
    harmonics()
