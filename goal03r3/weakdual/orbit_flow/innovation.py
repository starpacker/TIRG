"""Interval dynamics constants and upper range of the additional static integral."""
from mpmath import iv
iv.dps=45
R=iv.mpf
sq=iv.sqrt

def constants(verbose=True):
    A=R('.0006')
    B=R('.28')
    L=R('.38')
    X=R('.13')
    D=R(48)
    d=R('.0006')
    k=R('.09')
    mu=R('1.138')
    tau=32*R('.95')*L*A
    gain=R('.95')*L-L*L*mu**2*(1+A)/2
    # Derivative lower of the clipped Gaussian average.
    assert sq(A)<R('.025')
    t=R('1.975')
    z=R(0)
    from math import factorial
    for j in range(26):
        z+=(-t**2/2)**j/(factorial(j)*(2*j+1))
    assert 2*t*z/sq(2*iv.pi)>R('.95')
    bound=sq(A)*(2+sq(A))
    assert 4*bound<B
    V=A*(1+A)
    cross=R(0)
    fourth=R(0)
    tap=R(0)
    f=(1-R('.008'))**-2
    assert f**16<=mu**2
    for i in range(16):
        cross+=k*f**i*(f-1)*sq(i*V)/2
        tap+=A*fourth/B**4
        fourth+=V*(6*i*V+4*bound*sq(i*V)+bound**2)
    call=mu*d*120*V/(4*X)
    protect=iv.exp(-15)*(iv.exp(2*mu*(k+B*L))-iv.exp(2*mu*k))
    fixed=L*(cross+R('.95')*tap+call)+protect
    assert iv.log(32)<R('3.5')
    assert gain>0
    worst=R(0)
    for j in range(3000):
        low,up=R(j)/500,R(j+1)/500
        weight=iv.exp(R('.3')*up**2-low**4/24)
        c=R('.00375')*(15+R('8.05')*up**3)
        G=L*mu*B*(c+R('.04025'))+tau*(R('.0140625')+c)+gain*A
        initial=tau*R('3.5')*(12+R('.13')*R('56.5'))
        value=weight*(initial+16*(9*G+D*G**2))
        worst=max(worst,value.b)
    assert R('.6')*36-6**4/R(6)+6<0
    if verbose:
        print('uniform |T|',worst)
        print('tau, gain, cross, taper, drift, protection, fixed',*[float(a.b) for a in (tau,gain,cross,tap,call,protect,fixed)])
    return worst,tau,fixed
if __name__=='__main__':constants()

