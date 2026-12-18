
"""Independent static checks. FFT physical fields and direct mpmath quadrature."""
import numpy as np
from mpmath import mp,iv
from ray import Q,fixture,ray,poly
from slice import kernel
def grid(x):
    y=np.zeros((14,)*3,complex)
    for k,(a,b) in x.items():y[k]=complex(a,b)
    return y
def independent(x,w,n,u):
    # 14 > 4*3 so all retained products are alias free.
    t=np.fft.fftfreq(14,d=1/14)
    k=3*np.array(np.meshgrid(t,t,t,indexing='ij'))
    q=1+(k*k).sum(axis=0)
    def fft(f):return np.fft.fftn(f,norm='forward')*(q<=82.00001)
    def inv(f):return np.fft.ifftn(f,norm='forward').real
    def act(x):
        y=inv(x)
        return (.5*np.sum(q*abs(x)**2)+np.mean(y**4)/24,q*x+fft(y**3)/6)
    f=fft(sum(inv(1j*j*x)**2 for j in k))
    V,b=act(x)
    h=.001;g=.02
    delta=w+n*u
    y=x-h*b+delta
    H,by=act(y)
    A=h*g*g*np.vdot(f,f).real/4
    s=.5*g*np.vdot(f,delta).real
    D=H-V+np.sum(abs(x-y+h*by)**2-abs(delta)**2)/(4*h)
    return np.array([A,s,D,(y[1,0,0]*(1-1j)).real])
def verify():
    fixture0=fixture(1,Q(46,25))
    X,W,n=map(grid,fixture0)
    A,S,D,t,old=arm=ray(*fixture0)
    largest=0.
    for j in range(-5,6):
        v=Q(j,10)
        expected=np.array(list(map(float,[A,poly(S,v),poly(D,v),poly(t,v)])))
        largest=max(largest,np.max(abs(expected-independent(X,W,n,float(v)))))
    print('max absolute difference over FFT checks',largest)
    assert largest<1e-11
    # Independent high-precision approximate integral with exact T210.
    z,mass,yes,no,*_=kernel(arm,Q(67))
    mp.dps=60
    def f(q):return mp.mpf(q.numerator)/q.denominator
    def coeff(c):return [f(q) for q in c[::-1]]
    ss=coeff(S);dd=coeff(D);tt=coeff(t)
    h=mp.mpf('.001')
    root=mp.findroot(lambda v:mp.polyval(dd,v),(-.1,0))
    print('representative crossing',root)
    assert -.1<root<0
    def L(v):
        s=mp.polyval(ss,v)
        return mp.exp(-f(A)-v*v/(4*h))*mp.polyval(exp_terms,s)/mp.sqrt(4*mp.pi*h)
    exp_terms=[1/mp.factorial(i) for i in range(210,-1,-1)]
    def alpha(v):return mp.exp(-max(0,mp.polyval(dd,v)))
    pts=[-1,-.2,root,0,.2,1]
    oldphase=mp.exp(67j*f(old))
    def integrand(v):
        a=alpha(v)
        newphase=mp.exp(67j*mp.polyval(tt,v))
        # Encode accepted/rejected masses by a second independent integral.
        return L(v)*(a*newphase+(1-a)*oldphase)
    w=mp.quad(integrand,pts)
    branch=mp.quad(lambda v:L(v)*(alpha(v)+1j*(1-alpha(v))),pts)
    print('direct quadrature phase, accepted + i rejected',w,branch)
    for a,b in ((w.real,z.real),(w.imag,z.imag),(branch.real,yes),(branch.imag,no),(branch.real+branch.imag,mass)):
        x=iv.mpf(mp.nstr(a,57))
        assert b.a<x and x<b.b
    # Static symmetry test under field flip plus spatial translation by pi.
    def flip(T):return {k:(-(-1)**k[0]*a,-(-1)**k[0]*b) if k[0]>=0 else
                          (-(-1)**(-k[0])*a,-(-1)**(-k[0])*b) for k,(a,b) in T.items()}
    for p in ((1,0,0),(1,1,0),(1,2,0),(-2,-1,0)):
        assert np.allclose(grid(flip(fixture0[0]))[p],(-1 if p[0]==-2 else 1)*X[p])
    A1,S1,D1,t1,old1=ray(*map(flip,fixture0))
    assert A1==A and S1==[-q for q in S] and D1==D and t1==t and old1==old
    print('exact parity of static gate, score and A/B readouts verified')
if __name__=='__main__':verify()
