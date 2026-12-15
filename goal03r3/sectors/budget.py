"""Deterministic 30-coordinate truncation and dimensions. No film reads."""
from math import comb, prod
from pathlib import Path
import sys
import numpy as np

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / 'goal03r2'))
from marginal import R, iv, probs, radius, logtail


def hit(t, p):
    assert 0 < p < iv.exp(-t)
    return iv.exp(-(iv.sqrt(-iv.log(p)) - iv.sqrt(t))**2)


def costs():
    with np.load(root / 'out/steady/anchor.npz') as raw:
        var = raw['var']
    floors = ['.000747', '.000438', '.000223']
    assert all(R(float(v)) > R(w) for v, w in zip(var, floors))
    rho = [q*R(w) for q, w in zip([10, 19, 46], floors)]
    s, z = R(24), R('1.072')
    r = (s-1)/(s+1)
    assert r*z < 1
    u = (z-1)/(2*(s+1+(s-1)*z))
    b = [1-10*u/v for v in rho]
    assert min(b) > 0
    E = ((1-r*r)/(1-r*r*z*z))**15/prod(b)
    print('rho', *rho)
    print('positivity margins', *b)
    print('Mehler expectation bound', E)
    exc = 2*hit(14, probs[140])
    for N in (1750, 1900, 2000, 2100, 2200, 2250, 2300):
        cost = 3*iv.exp(14)*iv.sqrt(E/z**(N+1))
        print('N, bulk, hit, L1 per direction', N, cost.b, exc.b, (cost+exc).b)
    assert cost+exc < R('1.54e-21')

    # Combined only with the earlier log excess and 54th drive order.
    h0, excess = logtail()
    h, t = R(131), R(11)
    a = (h-4*t)/(8*t)
    excess += (h0-h)*hit(t, 2*probs[110])+iv.exp(-a*h+4*t*a*(a+1))/a
    for arm, step in [('A', 2), ('B', 1)]:
        gap = cost+exc+radius(54, step)
        print('N=2300', arm, 'L1, lower fee, upper fee, residual fee |u|<=1',
              gap.b, ((iv.log(3)+R(4)/3)*gap).b, (262*gap+excess).b, (6*gap).b)


def powers(h, rev):
    # Generating series for one sign-pair of a 5-time complex mode.
    # Return coefficients after clearing its denominator.
    if rev:
        f = lambda n: comb(n//2+2, 2)
        stride, order = 2, 5
    else:
        f = lambda n: comb(n+4, 4)
        stride, order = 1, 9
    vals = [f(j)*f(j+h) for j in range(stride*order)]
    return [sum((-1)**i*comb(order, i)*vals[j-stride*i] for i in range(j//stride+1))
            for j in range(len(vals))]


def conv(x, y):
    z = [0]*(len(x)+len(y)-1)
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            z[i+j] += a*b
    return z


def dimensions(N, arm):
    # Exact dimensions of the full polynomial space <=2N, after symmetry.
    k = {'A': (1, 2, 1), 'B': (1, 1, 1)}[arm]
    trace = []
    for rev in (False, True):
        stride, order = (2, 15) if rev else (1, 27)
        total = 0
        for h in range(2*N//sum(k)+1):
            h1 = powers(h, rev)
            poly = conv(conv(h1, h1), h1 if arm == 'B' else powers(2*h, rev))
            limit = N-(h*sum(k)+1)//2
            total += (2 if h else 1)*sum(x*comb((limit-i)//stride+order, order)
                                          for i, x in enumerate(poly) if i <= limit)
        trace.append(total)
    dim, fixed = trace
    selfdual = comb(N+15, 15)
    even, odd = dim+fixed+2*selfdual, dim-fixed
    assert even % 4 == odd % 4 == 0
    return dim, fixed, even//4, odd//4


if __name__ == '__main__':
    costs()
    for N in (2, 5, 90, 1750, 2300):
        for arm in 'AB':
            print('N, camera, identity, reversal, m, d', N, arm, *dimensions(N, arm))
