"""Deterministic tests for bridge.md. Requires NumPy only. No M1 critical data."""
import math
import itertools
import numpy as np
from numpy.linalg import solve, slogdet
from numpy.polynomial.legendre import leggauss

J = np.array([[0., -1.], [1., 0.]])
I = np.eye(2)


def covariance(t, s, omega):
    r = omega * (t - s)
    return np.exp(-abs(t-s)) * (np.cos(r)*I + np.sin(r)*J)


class Film:
    def __init__(self, omega, D, y, times):
        self.times = times
        self.D, self.omega, self.y = D, omega, y
        self.V = np.eye(y.size) + np.block([
            [D @ covariance(t, s, omega) @ D.T for s in times]
            for t in times])
        self.S = .5 * (slogdet(self.V)[1] + y @ solve(self.V, y))

    def cross(self, t):
        return np.vstack([self.D @ covariance(s, t, self.omega)
                          for s in self.times])

    def posterior(self, t):
        C = self.cross(t)
        return C.T @ solve(self.V, self.y), I-C.T @ solve(self.V, C)

    def future(self, t):
        j = self.D.shape[0]*np.count_nonzero(self.times <= t)
        F = self.cross(t)[j:]
        K = self.V[j:, j:] - F @ F.T
        return (-F.T @ solve(K, F), F.T @ solve(K, self.y[j:]))


def gaussian_kl(mu, cov, nu, cov2):
    delta = mu - nu
    return .5 * (np.trace(solve(cov2, cov)) - len(mu)
                 + delta @ solve(cov2, delta)
                 + slogdet(cov2)[1] - slogdet(cov)[1])


def check_ou(omega, h, gain, y):
    times = np.arange(5) * h
    D = np.array([[1., .17], [.21, .51]]) * gain
    f, b = [Film(w, D, y, times) for w in [omega, -omega]]
    revdata = Film(omega, D, y.reshape((-1,2))[::-1].ravel(), times)
    end = gaussian_kl(*f.posterior(times[-1]), np.zeros(2), I)
    revinit = gaussian_kl(*f.posterior(times[-1]), *revdata.posterior(0))
    N = -omega*J
    initial = gaussian_kl(*f.posterior(0), *b.posterior(0))
    start = gaussian_kl(*f.posterior(0), np.zeros(2), I)
    noise = 0.
    for j, t in enumerate(times):
        m, C = f.posterior(t)
        e = y[2*j:2*(j+1)] - D @ m
        noise += .5*(e @ e + np.trace(D @ C @ D.T))
    sums = np.zeros(10)
    xs, ws = leggauss(96)
    for t0 in times[:-1]:
        for x, weight in zip(xs, ws):
            t = t0 + (x+1)*h/2
            m, C = f.posterior(t)
            def inner(a, b):
                A, c = a
                B, d = b
                return (A @ m + c) @ (B @ m + d) + np.trace(A @ C @ B.T)
            u = f.future(t)
            z = b.future(t)
            d = (I-solve(C, I), solve(C, m))
            v = (omega*J, np.zeros(2))
            delta = (u[0]-z[0], u[1]-z[1])
            Nz = (N @ z[0], N @ z[1])
            # Derivative acts only on the posterior, not on B.
            B = revdata.future(times[-1]-t)
            K = f.cross(t)
            Kprime = np.vstack([
                D @ (np.sign(s-t)*I-omega*J) @ covariance(s,t,omega)
                for s in times])
            mp = Kprime.T @ solve(f.V,y)
            Cp0 = -Kprime.T @ solve(f.V,K)
            Cp = Cp0+Cp0.T
            speed = mp @ (B[0] @ m + B[1]) + .5*np.trace(Cp @ B[0])
            adv = tuple(vv+2*uu-dd for vv, uu, dd in zip(v,u,d))
            sums += weight*h/2*np.array([
                inner(u,u), inner(z,z), inner(delta,delta),
                inner(v,z), inner(d,Nz), inner(d,d), speed, inner(adv,B),
                inner(B,B), inner(u,B)])
    uu, zz, gg, vz, dNz, dd, speed, advB, BB, uB = sums
    L = b.S-f.S
    projected = max(vz, 0.)/math.sqrt(zz)
    errors = [abs(uu + start + noise - f.S),
              abs(L - (2*vz - gg - initial)),
              abs(vz - dNz), abs(speed-advB),
              abs(b.S - (end+noise+2*uB-2*speed-BB-revinit))]
    V = max(-speed, 0.)/math.sqrt(BB)
    assert L <= end - start + 2*math.sqrt(uu)*V + V*V + 1.e-9
    assert max(errors) < 2.e-8, errors
    assert dd <= 4*f.S+1.e-9
    assert np.sqrt(b.S) <= np.sqrt(f.S) + projected + 1.e-9
    assert projected <= abs(omega)*np.sqrt(dd)+1.e-9
    print(f'OU h={h:g} omega={omega:g} gain={gain:g} L={L:.8g} '
          f'upper={2*projected*np.sqrt(f.S)+projected**2:.8g} '
          f'max_abs_error={max(errors):.3g}')
    return L


def check_mask(R, rng):
    # Exact alias-free convolution for expressions of three modes with
    # frequencies R, R, 2R. Orthogonal grid FFT convention.
    L = 4*R + 3
    idx = np.array([k for k in itertools.product(range(-R, R+1), repeat=3)
                    if sum(x*x for x in k) <= R*R])
    ind = tuple(idx.T)
    pair = -idx[:, None, :] - idx[None, :, :]
    jj = tuple(pair.transpose(2,0,1))
    k = 9*np.sum(idx*idx, axis=-1)
    p = 9*np.sum(pair*pair, axis=-1)
    g = .02*math.sqrt(3/R)
    def fft(x):
        return np.fft.fftn(x, norm='forward')

    def field(coeff):
        grid = np.zeros((L,L,L), dtype=complex)
        grid[ind] = coeff
        return np.fft.ifftn(grid, norm='forward').real

    def draw():
        x = fft(rng.normal(size=(L,L,L)))[ind]
        return x/np.linalg.norm(x)
    X, a, b = 1.7*math.sqrt(R)*draw(), draw(), draw()
    phi = field(X)
    pc = np.clip(phi, -math.sqrt(R), math.sqrt(R))
    pe = phi - pc
    kdiff = k[None,:] - k[:,None]
    total = k[None,:] + k[:,None] + p + 3
    mat = lambda psi: -2*g*kdiff*fft(psi)[jj]/total
    M = mat(phi)
    msk = (np.abs(np.sqrt(k[:,None])-np.sqrt(k[None,:])) <= 3+1.e-12)
    msk |= ((k[:,None] <= 9) | (k[None,:] <= 9))
    orig = np.where(p<=9*R*R, M, 0.)
    part = mat(pc) + msk*mat(pe)
    tail = (~msk)*mat(pe)
    assert np.max(np.abs(orig-part-tail)) < 1.e-13
    for psi in [phi, pc, pe]:
        F = mat(psi)
        assert np.max(np.abs(F+F.T)) < 1.e-13
        assert np.max(np.sum(abs(F)**2,axis=1)) <= 4*g*g*np.mean(psi**2)+1.e-13
    # Heat evaluation of (10) using Parseval on the grid, with independent
    # spatial multiplication and quadrature of decaying exponentials.
    # Check integrand at several times and then check the full integral.
    spec = np.meshgrid(*([np.fft.fftfreq(L)*L]*3), indexing='ij')
    lam = 9*sum(t*t for t in spec)
    err = 0.
    nodes, weights = leggauss(18)
    cuts = [0.] + list(np.geomspace(.02/R**2,12.,11))
    integ = 0.
    for lo, hi in zip(cuts, cuts[1:]):
        for node, w in zip(nodes,weights):
            ell = (lo+hi+(hi-lo)*node)/2
            ht = np.exp(-ell*k)
            phic = np.fft.ifftn(fft(pc)*np.exp(-ell*lam), norm='forward').real
            spatial = (-2*g*np.exp(-3*ell)*np.mean(phic*(
                field(ht*a)*field(ht*k*b)-field(ht*k*a)*field(ht*b))))
            spectral = a @ ((-2*g*kdiff*fft(pc)[jj])*np.exp(-ell*total)) @ b
            err = max(err, abs(spatial-spectral))
            integ += spatial*w*(hi-lo)/2
    err = max(err, abs(integ-a @ mat(pc) @ b))
    assert err < 1.e-10, err
    print(f'sharp ball R={R} n={len(k)} selected={msk.sum()} '
          f'heat_max_abs_error={err:.3g}')


if __name__ == '__main__':
    rng = np.random.default_rng(7285)
    y = rng.normal(size=10)
    for w,h,g in [(0.,.004,3.),(12.,.004,4.),(5.,.11,2.),(3.,.004,28.)]:
        L1 = check_ou(w,h,g,y)
        L2 = check_ou(w,h,g,y.reshape((-1,2))[::-1].ravel())
        assert abs(L1+L2)<1.e-10
    for rad in (3,4):
        check_mask(rad, rng)
    print('PASS')
