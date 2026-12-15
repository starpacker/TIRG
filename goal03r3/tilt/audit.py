"""No random draws. Cross-check with independent algebra and signed scalar normal tests."""
import sys
from pathlib import Path
from math import exp,sqrt,pi
from mpmath import mp
import credit as c
sys.path.insert(0,str(c.base/'zero'))
import project
mp.dps=48

def normal_check(t):
    # Two extreme artificial signs. No physical model or proposals enter this check.
    t=mp.mpf(t)
    phi=lambda z: mp.exp(-z*z/2)/mp.sqrt(2*mp.pi)
    F=lambda z: mp.exp(-t*t/2)*mp.sinh(t*z)-t*z
    full=2*mp.quad(lambda z: phi(z)*F(z)**2,[0,1,10,mp.inf])
    assert abs(full-(mp.sinh(t*t)-t*t))<mp.mpf('1e-42')
    tail=mp.erfc(10/mp.sqrt(2))
    def E(fn):
        return 2*mp.quad(lambda z: phi(z)*fn(z),[0,1,10])+tail*fn(10)
    assert E(lambda z:F(z)**2)<full
    for sign in (-1,1):
        # A sign chosen according to which half-line the scalar is on.
        exact=mp.log(E(lambda z:mp.exp(sign*t*z)))-sign*t*E(lambda z:z)
        top=t*t/2+sign*E(F)
        assert exact<top
    print('Hermite residual norm squared',mp.nstr(full,12))

def field_check(sharp):
    u,v2,p=c.inputs(sharp)
    pay,rad=(project.sharp(False) if sharp else project.projection(verbose=False)[:2])
    clipped,tilt,reverse=c.credits(sharp)
    # Float recurrence for the linear dynamics and independent scalar Cauchy budget.
    b=sqrt((5*.00182)**2+.0004*123*125*exp(-250*.246)/(.508**63.5))
    t=sqrt(.008767/2)
    mean,var=0.,0.
    for j in range(48):
        e=float(u[j].b)
        odd=float(v2[j].b)
        r=float(rad[j].b)
        assert abs(r**2+float(pay[j].a)-odd)<1e-14
        loss=.001+b*sqrt(1+e**2+odd)+.3044*(t+e)+2.2808*(1+e)*t
        loss+=r*(.262+.00245*(sqrt(1+3.36944/2)/2+.102))
        mean+=.001*(2.2808-loss-2.45*mean)
        var=.99755**2*var+(.001*.247)**2
    m=mean-sqrt(var*float(v2[48].b))-12*float(p.b)
    m-=float(rad[48].b)*sqrt(4*exp(-18)/(216*sqrt(2*pi)))
    assert abs(m-float(clipped.a))<1e-14
    bound='.009173132' if sharp else '.00931475'
    assert (c.R('.163401822')-tilt-reverse)/12<c.R(bound)
    print('cap', '2.24' if sharp else '3', 'alternate clipped lower',m,'kappa <',bound)

if __name__=='__main__':
    for t in ('.03925','.0447'):
        normal_check(t)
    for sharp in (False,True):
        field_check(sharp)
