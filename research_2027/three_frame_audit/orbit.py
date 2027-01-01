"""Two independent radial quadratures, a positive analytic action-gap test and the rare-event scale."""
import json
from math import acosh, cosh, pi, sqrt, acos, log
from scipy.integrate import quad

def calc(D,u,b):
    b=abs(b)
    rho=cosh(1.5*pi*D/b)**(-1/3)
    zmax=acosh(rho**(-3))
    def rad(z):
        return rho*cosh(z)**(1/3)
    def integ(f,end):
        return quad(f,0,end,epsabs=2e-12,epsrel=2e-12,limit=200)[0]
    # g = rho cosh(z)^(1/3), dt = dz/(3 D u g^2)
    def one(f):
        return 2*integ(lambda z:f(rad(z))/(3*D*u*rad(z)**2),zmax)
    # g = rho + y^2, factor out the endpoint square root
    def two(f):
        def val(y):
            x=rho+y*y
            div=sum(x**k*rho**(5-k) for k in range(6))
            return 2*f(x)/(D*u*sqrt(div))
        return 2*integ(val,sqrt(1-rho))
    T=one(lambda r:1)
    phi=one(lambda r:b*u*r*r)
    slope=u/2*(1+sqrt(1-rho**6))
    J=u/4+one(lambda r:D*u*u/4*(2*r**6-rho**6))
    J2=slope/2-D*u*u*rho**6*T/8
    errors=[abs(T-two(lambda r:1))/T,
            abs(phi-pi),abs(two(lambda r:b*u*r*r)-pi),
            abs(J-J2),abs(J-u/4-two(lambda r:D*u*u/4*(2*r**6-rho**6)))]
    if max(errors)>1e-9: raise ValueError(errors)
    # A sufficient inequality. Float outputs are diagnostics, not rigorous intervals.
    e=1.
    for _ in range(256):
        z=e/slope+2*sqrt(D*T*e)
        angle=2*acos(1/(1+e/slope))+b*u*T*z*(2+z)+4*sqrt(D*T*e)/rho
        if z < rho/2 and angle < pi/2: break
        e*=.5
    else: raise ValueError("no gap")
    return {k:float("%.11g"%v) for k,v in dict(D=D,u=u,b=b,rho=rho,T=T,theta=phi,
        I=J,action_gap_test=e,angle_test=angle,clean_tail_coefficient_base10=J*T*T/log(10)).items()}
if __name__=="__main__":
    print(json.dumps({k:calc(*p) for k,p in {
        "A":(.70,.25,.90),"B":(.85,.40,.70),"C":(.60,.15,1.05),"weak":(.85,.40,.35)
    }.items()},indent=2))
