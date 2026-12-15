"""Independent finite transfer, Gaussian diagonalization and phase stress test."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb, factorial
import numpy as np
from budget import dimensions, R, iv, root


def finite():
    # Uniform 6-ring, true self-loop. Two-symbol readout plus unit noise.
    # s=1, constant |mu|=1. Report coefficient of exp(-5/4) in p_N/G_1.
    n = 5
    sign = np.array([1, 1, -1, 1, -1, -1])
    I = np.eye(6, dtype=int)
    y = [2, 1, -1, 3, -2]
    for g in [0, 2, -2]:
        K = (F(3,10)*I+F(7+2*g,20)*np.roll(I,1,1)+F(7-2*g,20)*np.roll(I,-1,1))
        P = np.linalg.matrix_power(K, 4)
        def value(obs, paired):
            def mul(a, b, M):
                return np.convolve(a, b)[:M+1]
            # Recurrence for exp(c*t - a*t^2/2).
            def poly(c, a, M):
                z = [F(1), c]
                for j in range(1,M):
                    z.append((c*z[j]-a*z[j-1])/(j+1))
                return np.array(z, object)
            if paired:
                # Two degree counters from the squared amplitude.
                t = np.full((6,n+1,n+1),F(0),object)
                t[:,0,0] = F(1,6)
                for it, b in enumerate(obs):
                    if it:
                        t = (P.T@t.reshape(6,-1)).reshape(t.shape)
                    for j in range(6):
                        z = poly(F(int(b*sign[j]),2), F(1,4), n)
                        L = np.array([np.r_[np.zeros(i, int), z[:n+1-i]]
                                      for i in range(n+1)], object)
                        t[j] = L.T@t[j]@L
                val = t.sum()
            else:
                # First obtain up to 2n moments of sum y_i mu_i / 2.
                t = np.full((6,2*n+1),F(0),object)
                t[:,0] = F(1,6)
                for it,b in enumerate(obs):
                    if it:
                        t = P.T@t
                    for j in range(6):
                        t[j] = mul(t[j],poly(F(int(b*sign[j]),2),0,2*n),2*n)
                moments = t.sum(0)*np.array([factorial(i) for i in range(2*n+1)],object)
                coeff = poly(0,F(5,4),n)
                z = [sum(coeff[:n+1-j])/factorial(j) for j in range(n+1)]
                val = moments@np.convolve(z,z)
            return val - sum(F(5,4)**i/factorial(i) for i in range(n+1))
        vals = [value(obs, True) for obs in (y,y[::-1])]
        assert vals == [value(obs, False) for obs in (y,y[::-1])]
        print('finite ring, g, odd numerator coefficient',g,vals[0]-vals[1])
        if g == 0:
            assert vals[0] == vals[1]
        elif g == 2:
            assert vals[0] != vals[1]
            pos = vals
        else:
            assert vals == pos[::-1]


def gaussian():
    # Exact five-frame complex OU covariance, repeated three times.
    rot = np.exp(-.08)*np.array([[np.cos(.3),-np.sin(.3)],[np.sin(.3),np.cos(.3)]])
    sig = 85*np.block([[np.linalg.matrix_power(rot if i>=j else rot.T,abs(i-j))
                        for j in range(5)] for i in range(5)])
    vals = np.repeat(np.linalg.eigvalsh(sig),3)
    s, N = 24., 60
    r = (s-1)/(s+1)
    grid, wt = np.polynomial.hermite_e.hermegauss(N+1)
    pol, alt = [1.], [1.]
    for v in vals:
        h = (v+1-s)/(v+1+s)
        def series(t):
            return [comb(2*i,i)*(t/4)**i for i in range(N+1)]
        c = np.sqrt((1-r*r)*(s+1)/(s+1+v))
        pol = np.convolve(pol, c*np.convolve(series(r),series(h))[:N+1])[:N+1]
        # Alternative: orthogonality integral of the amplitude by degree.
        m = grid*np.sqrt(v*(s+1)/(s+1+v))
        a = [np.ones_like(m), np.sqrt(s)*m/(1+s)]
        for j in range(1,N):
            a.append((a[1]*a[j]-r*np.sqrt(j)*a[j-1])/np.sqrt(j+1))
        b = c*((np.array(a)**2)@wt)/np.sqrt(2*np.pi)
        alt = np.convolve(alt,b)[:N+1]
    assert np.max(abs(pol-alt)) < 1e-14
    print('OU, max abs, retained mass to 60',np.max(abs(pol-alt)),pol.sum())
    # Matrix identity for the weighted generating series, no samples.
    z = 1.072
    u = (z-1)/(2*(s+1+(s-1)*z))
    exact = ((1-r*r)/(1-(r*z)**2))**15*np.linalg.det(np.eye(10)-2*u*sig)**(-1.5)
    h = (vals+1-s)/(vals+1+s)
    det = np.prod(np.sqrt((1-r)*(1-h)/((1-r*z)*(1-h*z))))
    assert abs(exact/det-1) < 1e-12
    print('OU, weighted series and Mehler determinant', det, exact)


def phase():
    # 03R.2 counterexample, other modes absent, all 30 real noise coordinates kept.
    with np.load(root / 'out/steady/anchor.npz') as raw:
        t = R('.2')/R(float(raw['var'][0]))
    def attenuation(n):
        a = R(n)/2
        c = iv.exp(-t)*t**a*iv.gamma(1+a)/factorial(n)
        y = c
        for j in range(600):
            c *= t*(a+j+1)/((j+1)*(n+j+1))
            y += c
        return y
    mu = R('.05')*attenuation(30)**3*attenuation(45)**2/4
    # No use of Gibbs or clock assumptions for this example.
    s, z = R(24), R('1.072')
    r = (s-1)/(s+1)
    u = (z-1)/(2*(s+1+(s-1)*z))
    a = ((1-r*r)/(1-(r*z)**2))**15*iv.exp(u*10*t)
    err = 3*iv.sqrt(a/z**2301)
    assert err < R('1e-25') and mu > R('2.26e-5')
    print('phase mean lower, N=2300 L1 upper, KL lower exact noisy law',mu.a,err.b,(8*mu**2).a)
    assert 8*mu**2 > R('4.11e-9')


def count():
    for arm, ks in [('A',[(1,0),(1,1),(1,2)]),('B',[(1,0),(1,1),(-2,-1)])]:
        def vec(i):
            return [(-1)**(i%2)*x for x in ks[i//10]]
        d, r, c, rc = 0, 0, 0, 0
        for j in range(5):
            for p in combinations_with_replacement(range(30),j):
                if any(sum(row) for row in zip(*map(vec,p))):
                    continue
                rev = sorted(i//10*10+8-2*((i%10)//2)+i%2 for i in p)
                conj = sorted(i^1 for i in p)
                d += 1
                r += tuple(rev)==p
                c += tuple(conj)==p
                rc += conj==rev
        assert (d,r,(d+r+c+rc)//4,(d-r+c-rc)//4) == dimensions(2,arm)
        print('complex monomials, order <=4',arm,d,r,c,rc)


if __name__ == '__main__':
    count()
    finite()
    gaussian()
    phase()
