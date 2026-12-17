"""Power-difference second moment. No startup fit or new static experiment."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'increment'))
from bound import R,iv,xnorm,gnorm,sqrt,h
iv.dps=44
def price(verbose=False):
    X=lambda p:xnorm(0,p)
    G=lambda p:gnorm(0,p)
    M=lambda p:X(p)+h*G(p)
    t=2*h
    # IBP E Re(X bar(G))=1 in two real dimensions.
    m2=X(2)**2-2*h+h*h*G(2)**2
    # IBP of (u dot G) along this two-dimensional real plane.
    # E (Re X bar(G) - 1)^2 = (2+E u^T Hess(H) u)/4.
    # Hess contribution from the quartic is at most ||field||^2
    # because cos^2 + sin^2 = 1 in the Fourier plane.
    xg=sqrt((2+2*10*X(2)**2+2*X(4)**2*R('4.26'))/4)
    drift=h*(2*xg+h*G(4)**2)
    j1=drift**2+2*t*m2+t**2
    # Conditional second moment of (|proposal|^4 - |current|^4).
    diff=h*G(8)*(M(8)+X(8))*(M(8)**2+X(8)**2)+4*t*M(4)**2+2*t**2
    j2=diff**2+8*t*M(6)**6+52*t**2*M(4)**4+80*t**3*m2+20*t**4
    def spectrum(j,v):
        assert 0<j<2*v
        return 2*v*(1-(1-j/(2*v))**16)
    var=X(2)**2/10
    # E f^2 >= (E f)^2 >= G(2)^-4 by IBP.
    v2=X(8)**8-1/G(2)**8
    a=spectrum(j1,var)
    b=spectrum(j2,v2)
    # Active even projection, just as in the stopped B price.
    q,r=R('.162422'),R('.228682')
    power=a+r*sqrt(b)
    noise=R('.000748')
    read=2*noise*(2*X(2)**2+(q+r)*sqrt(var/3))+2*noise**2
    hit=R('2.638e-9')*R('4.2')**2
    if verbose:
        print('passive jumps, variances, lag bounds',*[float(x.b) for x in (j1,j2,var,v2,a,b)])
        print('stopped field, readout, real hit',*[float(x.b) for x in (power,read,hit)])
        print('A second upper', (power+read+hit).b)
    return (power+read+hit).b
if __name__=='__main__':price(True)
