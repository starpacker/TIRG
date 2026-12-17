"""Reversible midpoint identity and shell projection for camera A."""
from power import R,iv,gnorm,sqrt,h,covariance,radial

def inputs():
    G=lambda p:gnorm(0,p)
    high=covariance()
    U=radial()
    assert U[1]>high
    U[1]=high
    X=lambda p:U[p//2]**(R(1)/p)
    low=1/G(2)**2
    # E u^T Hess u for the two-dimensional real mode plane.
    J=20*high+2*R('4.26')*sqrt(U[2])
    D2=(6+J)/4
    low2=4*low**2/D2
    var=U[2]-low**2
    q4=X(8)*G(8)
    # True mean jump bound for the squared modulus.
    t=2*h
    m2=high-2*h+h*h*G(2)**2
    drift=h*(2*sqrt(D2-1)+h*G(4)**2)
    jump=drift**2+2*t*m2+t*t
    assert 0<jump<2*var
    a=2*var*(1-(1-jump/(2*var))**16)
    # F=|X|^2, S=|X-hG/2|^2, e=S-F.
    e4=h*q4+(h*h/4)*G(8)**2
    e2=h*sqrt(D2)+(h*h/4)*G(4)**2
    s1=high-h+(h*h/4)*G(2)**2
    # E(F Re(X*G))=2 E F
    s2=U[2]-4*h*low+h*h/2*sqrt(U[2])*G(4)**2+e2**2
    # E (avg S)^2 via even Poincare.
    ms2=high**2+high/30-2*h*low+h*h/2*sqrt(U[2])*G(4)**2+e2**2
    return locals()

def fourth(alpha,p):
    high,U,low,D2,e4,e2,s1,s2,ms2,low2,G=[p[k] for k in ('high','U','low','D2','e4','e2','s1','s2','ms2','low2','G')]
    # H = alpha |X-hG/2 + eta|^2 - F - alpha(t-h), eta independent CN(0,t).
    t=8*h
    r=1-alpha
    assert 0<=alpha<=1
    # H=alpha A+D with A conditionally centered. D=-rF+alpha(e+h).
    d4=r*U[4]**R('.25')+alpha*(e4+h)
    dmean=alpha*h*h/4*G(2)**2-r*low
    # E S(e+h)=E F(e+h)+E e^2+h E e.
    s_e=-h*low+h*h/4*sqrt(U[2])*G(4)**2+e2**2+h*(-h+h*h/4*G(2)**2)
    s_f=low2-2*h*high
    # E D gamma
    dgamma=2*t**3*dmean+6*t*t*(alpha*s_e-r*s_f)
    # sigma^2=t^2+2t S. Conditional variance of H^2
    b0=8*t**4+32*t**3*s1+8*t*t*s2
    b2=t**4+4*t**3*s1+4*t*t*s2
    # Average over the three equivalent complex legs BEFORE taking the passive squared moment.
    meanvar=t**4+4*t**3*s1+4*t*t*ms2
    sqmean=(alpha**2*sqrt(meanvar)+d4*d4)**2
    avgvar=(alpha**4*b0+4*alpha**3*dgamma+4*alpha**2*d4*d4*sqrt(b2))/3
    return 16*(sqmean+avgvar)

def price(verbose=False,projected=True):
    p=inputs()
    # Time-48 projected radii and even prefix discount from vector/even.md.
    q,r=R('.162422'),R('.228682')
    weight=r
    if projected:
        q,r=R('.138505'),R('.200861')
        weight=sqrt(weight**2-R('.00719710'))
    a=p['a']
    high=p['high']
    b,k=min((fourth(R(k)/1000,p).b,k) for k in range(800,1001))
    assert b>(1+weight**2)*a*a
    power=a+weight*sqrt(b-a*a)
    noise=R('.000748')
    read=2*noise*(2*high+(q+r)*sqrt(high/30))+2*noise**2
    hit=R('2.638e-9')*R('4.2')**2
    total=power+read+hit
    if verbose:
        print('projected, alpha units 1e-3',projected,k)
        print('passive jump, variance, lag bounds',*[float(x.b) for x in (p['jump'],p['var'],a,b)])
        print('weight, stopped field, readout, real hit',*[float(x.b) for x in (weight,power,read,hit)])
        print('A second upper',total.b)
    return total.b
if __name__=='__main__':
    iv.dps=47
    price(True,False)
    price(True,True)
