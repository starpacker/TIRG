"""Independent deterministic identities for the local integrals, using no random input."""
from points import *
def upper_poly():
    # Tangent minorant of (1-exp(-y))/y over nonnegative y.
    for t in np.geomspace(1e-6,1e3,50):
        entries=np.r_[-np.geomspace(1e-4,100,100),0.,np.geomspace(1e-6,1000,100)]
        v=-np.expm1(-t)
        a=2*v/t-np.exp(-t)
        b=(v-t*np.exp(-t))/(t*t)
        error=-np.expm1(-relu(entries))-a*entries+b*entries**2
        assert np.min(error)>-1e-12
    print('support on both sides of zero PASS')
def exact_spectra():
    o=Fiber()
    ids=np.array(o.wave[:,o.P>0].T)
    # Directly enumerate each triple frequency, counting no modulo wrapping.
    c=np.zeros_like(o.P);d=np.zeros_like(c);l=np.zeros_like(c);t=np.zeros_like(c)
    for k in ids:
        a=ids[:,None]+ids[None,:]
        if np.all(k==0):np.add.at(c,tuple(a.transpose(2,0,1)),1)
        b=a+k
        j=np.sum(b*b,axis=2)<=9
        p=tuple(b[j].T)
        total=3+9*((k*k).sum()+(ids*ids).sum(1)[:,None]+(ids*ids).sum(1)[None,:])
        np.add.at(d,p,1)
        np.add.at(l,p,total[j])
        np.add.at(t,p,total[j]**2)
    for a,b in zip((c,d,l,t),(o.K2,o.K3,o.L3,o.M3)):assert np.array_equal(a,b)
    print('nonperiodic triple sums',int(o.K4),int(l.sum()),int(t.sum()))
def linear():
    o=Fiber()
    x=cases(o)[6][1]
    m=x-h*o.G(x)
    b=cases(o)[-1][2]
    w=b-h*o.deriv(x,b)+h*o.force(x)
    e=cases(o)[7][1]
    e/=norm(e)
    h2,h3,h4=o.hermite(x,m,e)
    t=np.arange(-2,3)
    p=np.polynomial.polynomial.polyfit(t,[o.Dmean(x,m+s*i*e)[0] for i in t],4)
    assert np.max(abs(p[2:]-(h2,h3,h4)))<2e-12
    o.local(x,m)
    assert norm(o.proj(w)-w)<1e-12
    H=h*h*o.addq*four(m*w)[o.sums]+four(w*o.f+m*(h*h*o.lin(w)-h*(w-b)))[o.sums]
    # Directly apply the quadratic form by differentiation of low-order contractions.
    a=(four(e)[o.P>0].conj()@H@four(e)[o.P>0]).real
    q=2*h*h*dot(o.lin(e),e*m*w)+dot(e*e,w*o.f+m*(h*h*o.lin(w)-h*(w-b)))
    assert abs(q-a)<2.e-14
    print('quartic half-space contractions',h2,h3,h4,'HS matrix probe',a)
def tangent():
    # A=theta u^T - u theta^T, the algebra of delta(A grad D) is exact.
    ids=np.arange(1.,18.)
    x=np.sin(2*ids)
    d=np.cos(.41*ids)
    u=d/np.linalg.norm(d)
    r=np.sin(1.13*ids)
    t=r-u*(u@r);t/=np.linalg.norm(t)
    A=np.outer(t,u)-np.outer(u,t)
    L=np.sin(ids[:,None]*ids[None,:])
    B=L@x
    V=A@(d+B)
    assert abs(V@(d+B))+abs(np.trace(A@L))<1e-12
    assert abs(x@V-np.linalg.norm(d)*(x@t)-(x@t)*(u@B)+(x@u)*(t@B))<1e-12
    print('skew gradient, divergence, cancellation PASS')
if __name__=='__main__':
    assert __debug__
    upper_poly()
    exact_spectra()
    linear()
    tangent()
