"""Shell-by-shell terminal energy and secant checks for the real M1 model."""
from fractions import Fraction as F
from check_terminal import pi, a, n, root, down, up

a2=F(243,2500)
n1=4*pi.hi/5
N=256
def thermal(beta,Z,G,Q,end=False):
    A=H=L=g=F(0)
    for j in range(N):
        l,r=F(j,N),F(j+1,N)
        k=((l+r)/2)**2
        y=9*k-beta
        z=F('3.5') if end else Z
        w=root(y*y+y*z/3+Q/36+4*a2*k*G/3,10**7)
        if end:
            w+=F(1,2)
            z0=F('.96')
            slope=F(27)
            u=2*w*(Z-z0)/slope
            assert u<64
            z=up(z0+slope/(2*w)*(1-down((1-u/64)**64)))
        assert w>beta
        d=down(4*w/((w+y)**2+(w+y)*z/3+Q/36+4*a2*k*G/3),10**8)
        assert d>0
        c=w-beta
        f0=2*d-d*d*(c*c+c*z/3+Q/36)/(4*w)
        f1=-d*d*(18*c+3*z+4*a2*G/3)/(4*w)
        f2=-d*d*81/(4*w)
        # b(k) = 2d-d^2 I(k) nonnegative on each shell.
        assert f0+f1*r*r+f2*r**4>0
        m=[(r**p-l**p)/p for p in (3,5,7,9)]
        A+=down(4*pi.lo*sum(f*t for f,t in zip((f0,f1,f2),m)))
        H+=down(4*pi.lo*sum(f*t for f,t in zip((f0,f1,f2),m[1:])))
        L+=down(4*pi.lo*sum(f*t for f,t in zip((f0,f1,f2),m[2:])))
        g+=up(4*pi.hi*d*m[1])
    return A,H,L,g

def audit(beta,rho,levels):
    beta,rho=F(beta),F(rho)
    levels=[tuple(map(F,t.split())) for t in levels]
    assert levels[0]==(12,12)
    assert 2*n.hi+24*beta-(F(1,9)-a2/72)*144<0
    assert F('.204')*rho**2 > 4*beta*rho +12*n.hi
    for j,(Z,G) in enumerate(levels):
        Q=rho*Z
        A,H,L,g=thermal(beta,Z,G,Q)
        print('beta',beta,'Z',Z,'G',G,'Q',Q,'thermal >=',down(A,10**6))
        if j+1<len(levels):
            z,h=levels[j+1]
            assert G>=h>H and Z>=z>9*beta
            assert z*z+162*H>18*n.hi+18*beta*z+18*a.hi*g*(root(Z-A)+F(1,10**12))
            assert F('16.542')*(L+(h-H)**2/(Z-A))>2*beta*h+2*n1
            assert F('16.542')*(h-H)>beta*(Z-A)
    if beta==F('.15625'):
        assert A>F('.798')
        assert 18*G+Q/9+a.hi*(root(G*Q)+F(1,10**12))-2*n.lo<27
        D=thermal(beta,Z,G,Q,True)[0]
        print('low Z thermal >=',down(D,10**6))
        assert D>F('.875')
        m=F('.47')
        def threshold(q):
            return 6*(beta+F('.002'))-(q*q+q*m+m*m)/3
        assert threshold(F('.45'))<F('.798')
        for q in [F('.05'),F('.45')]:
            assert q*q+threshold(q)<F('.955')
        assert threshold(F('.05'))<F('.875')
    else:
        assert A>F('.770')

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Do not disable assertions')
    audit('.15625','17.5',['12 12','7.5 1.8','6.45 1.2','6.2 1.1','6.1 1.08'])
    audit('.234','18.5',['12 12','8 1.7','7.4 1.3','7.25 1.22'])
    print('All instantaneous bounds certified.')
