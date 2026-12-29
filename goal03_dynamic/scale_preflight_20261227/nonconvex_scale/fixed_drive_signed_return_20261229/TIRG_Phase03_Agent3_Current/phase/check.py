"""Deterministic algebra checks only. No physical model sampling."""
import numpy as np

rng = np.random.default_rng(43061)
def noise(shape):
    return rng.normal(size=shape) + 1j*rng.normal(size=shape)

def unit(z):
    return z/abs(z)

def c(y):
    return (y*y[:, ::-1]).sum(axis=1)

def phase(y, mid):
    return unit(y[:, 2])**2 if mid else unit(c(y))

def C(y, mid):
    return phase(y, mid).conj()[:, None]*y

def check_movie(n):
    y = noise((3, 5))
    for mid in (True, False):
        h = C(y, mid)
        assert np.linalg.norm(C(h, mid)-y) < 1e-11
        assert np.linalg.norm(abs(h)-abs(y)) < 1e-13
        assert np.linalg.norm(C(h.conj(), mid)-y.conj()) < 1e-11
        alpha = rng.normal(size=3)
        alpha -= n*(alpha@n)/(n@n)
        a = np.exp(1j*alpha)[:, None]
        assert np.linalg.norm(C(a*y, mid)-a.conj()*h) < 1e-11
        defect = np.linalg.norm(h-y[:, ::-1].conj())**2
        if not mid:
            assert abs(defect - (2*np.linalg.norm(y)**2-2*abs(c(y)).sum())) < 1e-10
        else:
            assert np.linalg.norm(h[:, 2]-y[:, 2].conj()) < 1e-11
    g = unit(y[:, 0]).conj()**2
    chi = np.angle(np.prod((unit(c(y))*g)**n))
    w = 1/(n*n/abs(c(y))).sum()
    d = -chi*w*n/abs(c(y))
    alpha = g*unit(c(y))*np.exp(1j*d)
    assert abs(np.prod(alpha**n)-1)<1e-11
    z = alpha[:,None]*(g[:,None]*y)[:, ::-1].conj()
    extra = np.linalg.norm(y-z)**2 - (2*np.linalg.norm(y)**2-2*abs(c(y)).sum())
    assert (4/np.pi**2)*w*chi**2-1e-10 <= extra <= w*chi**2+1e-10

def check_jac(mid):
    z = rng.normal(size=10)
    def f(x):
        h = C((x[:5]+1j*x[5:])[None, :], mid)[0]
        return np.r_[h.real, h.imag]
    eps=2e-6
    jac=np.array([(f(z+eps*e)-f(z-eps*e))/(2*eps) for e in np.eye(10)])
    assert abs(abs(np.linalg.det(jac))-1) < 1e-6

def check_prediction():
    # A single conditioned middle value, arbitrary finite latent prior.
    V=rng.normal(size=(43,24))
    logp=rng.normal(size=43)
    b=rng.normal(size=24)
    t=rng.random()
    u=np.repeat(unit(noise(3))**2,4)
    def J(x):
        z=u*(x[:12]-1j*x[12:])
        return np.r_[z.real,z.imag]
    def iterms(x):
        norm=(V*V).sum(axis=1)
        power=logp+V@x-t*norm/2
        p=np.exp(power-power.max())
        p/=p.sum()
        grad=p@V
        time=-p@norm/2
        lap=p@norm-grad@grad
        return grad,time+lap/2
    m,e=iterms(b)
    f,k=iterms(J(b))
    delta=m-J(f)
    assert abs(e-k+m@delta-delta@delta/2)<1e-11
    assert np.linalg.norm(J(J(b))-b)<1e-12

def check_velocity():
    x,y,p,q=noise(4)
    a,b=(np.conj(x)*p),(np.conj(y)*q)
    g=abs(a.real)/abs(x)+abs(b.real)/abs(y)
    g+=min(abs(x),abs(y))*abs(a.imag/abs(x)**2-b.imag/abs(y)**2)
    u=unit(noise(1)[0])
    d=x-u*np.conj(y)
    dp=p+u*np.conj(q)
    assert abs((np.conj(d)*dp).real)/abs(d)<=g+1e-12

for n,d in ((np.array([1,-2,1]),np.array([1,1,1])),
            (np.array([1,1,-1]),np.array([1,1,2]))):
    for _ in range(256):
        check_movie(n)
        check_prediction()
        check_velocity()
    for _ in range(32):
        check_jac(False)
        check_jac(True)
    x=np.array([1j,1,1])
    assert n@d==0
    assert abs(np.prod(x**n)-1j)<1e-14
    phi=x[:,None]*np.exp(.5j*np.pi*d[:,None]*np.arange(5))
    assert np.linalg.norm(C(phi, True)-phi[:,::-1].conj())<1e-12
    assert abs(abs(phi[0,1]-x[0]*np.exp(-.5j*np.pi*d[0]))-2)<1e-13
    print("PASS",n.tolist(),"256 movie, predictor and angular cases, 64 Jacobians and coherent limits")
