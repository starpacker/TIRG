"""Optional deterministic martingale constants for the second fixed integral.
All scalar prices including the mean-density coefficient stay unchanged.
"""
from mpmath import iv
from math import comb,prod,factorial
R=iv.mpf
sq=iv.sqrt

def improved(verbose=True):
    A=R('.0006')
    B=R('.28')
    L=R('.38')
    X=R('.13')
    d=R('.0006')
    k=R('.09')
    mu=R('1.138')
    # Positive-part expectation for clipping is even and convex in the shift.
    phi=iv.exp(-2)/sq(2*iv.pi)
    below=sum(R(-2)**j/(factorial(j)*(2*j+1)) for j in range(30))
    q=R('.5')-2*below/sq(2*iv.pi)
    V=R('.923')
    assert 1+A-4*phi+6*q<V
    root=sq(A)
    u=root*(2+root)
    assert u<B
    nmax=24
    raw=[R(1)]
    centered=[R(1),R(0)]
    for i in range(1,nmax+1):
        if i%2:
            raw.append(i*root*raw[-1])
        else:
            raw.append(sum(comb(i,2*j)*prod(range(1,2*j,2))*A**(i//2-j)
                           for j in range(i//2+1)))
        if i>1:
            shifted=sum(comb(i,j)*root**(i-j)*raw[j] for j in range(i+1))
            centered.append(min((V*(2+root)**(i-2)).b,shifted.b))
    moments=[R(1)]+[R(0)]*nmax
    cross=R(0);tap=R(0)
    f=(1-R('.008'))**-2
    hints=[]
    for i in range(16):
        cross+=k*f**i*(f-1)*sq(moments[2])/2
        # Uniform bound of (|M|-(B-u))_+/u by any even power.
        fees=[(moments[j]*(j-1)**(j-1)/(j**j*u*(B-u)**(j-1))).b for j in range(2,nmax+1,2)]
        tap+=A*min(fees)
        hints.append(2*(1+fees.index(min(fees))))
        nxt=moments.copy()
        for j in range(2,nmax+1,2):
            nxt[j]+=sum(comb(j,l)*moments[j-l]*root**l*centered[l] for l in range(2,j+1))
        for j in range(1,nmax,2):nxt[j]=sq(nxt[j-1]*nxt[j+1])
        moments=nxt
    call=mu*d*120*A*V/(4*X)
    protect=iv.exp(-15)*(iv.exp(2*mu*(k+B*L))-iv.exp(2*mu*k))
    fixed=L*(cross+R('.95')*tap+call)+protect
    if verbose:
        print('taper powers',*hints)
        print('analytic cross, taper, drift, protection, fixed',*[float(a.b) for a in (cross,tap,call,protect,fixed)])
    return fixed.b
if __name__=='__main__':
    iv.dps=45
    print('fixed upper',improved())
