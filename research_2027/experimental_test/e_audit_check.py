"""Data-free replication of the timing, overlap and counting audit."""
import itertools
import math
from pathlib import Path
import runpy
import numpy as np

# No CLI entry point, archive, network call or experiment file is invoked.
here = Path(__file__).resolve().parent
source = here / 'frozen.py'
if not source.is_file():
    source = here / 'TIRG/research_2027/experimental_test/frozen.py'
protocol = runpy.run_path(str(source), run_name='countercheck')
q = .22
lams = (.5, .9, .99)
r = q / (1 - q)
A = np.array([-r, 1.])
W = [1 - lam * np.outer(A, A) for lam in lams]
logs = np.array([[math.log(w[0, 0]), math.log(w[0, 1]), math.log(w[1, 1])] for w in W])
assert protocol['M'] == 61200 and protocol['CUT'] == math.log(6120000)


def brute(bits, k):
    stock = protocol['scores'](bits, k)
    y = [int(a) for a in bits]
    for lag, key in ((k, 'pair'), (2*k, 'pair2')):
        n = len(y) - lag
        ab = [(y[j], y[j+lag]) for j in range(n)]
        positives = sum(a+b for a, b in ab)
        flips = sum(a != b for a, b in ab)
        mu = positives / (2*n)
        rho = None if not 0 < mu < 1 else 1 - flips / n / (2*mu*(1-mu))
        s = stock[key]
        assert s[:2] == [positives, flips]
        assert (s[2] is None and rho is None) or abs(s[2] - rho) <= 1e-13
        assert s[3] == (flips > 0 and positives * (2*n - positives) > 2*n*flips)
    scores = []
    for g in (0, 1):
        hist = [0, 0, 0]
        ll = np.zeros(3)
        for phase in range(k+g):
            labels = []
            j = phase
            while j + k < len(y):
                labels.append(y[j] ^ y[j+k])
                j += k+g
            for a, b in zip(labels, labels[1:]):
                hist[a+b] += 1
                ll += np.log([w[a, b] for w in W]) / (k+g)
        assert hist == stock['hist'][g]
        assert max(abs(ll - stock['logs'][g])) < 5e-10
        scores.append(ll)
    # T can be reconstructed without any three-point count.
    n = len(y) - 2*k
    fleft = sum(y[j] != y[j+k] for j in range(n))
    fright = sum(y[j+k] != y[j+2*k] for j in range(n))
    f2 = sum(y[j] != y[j+2*k] for j in range(n))
    a, b, c = logs.T
    alt = (n*a + (c-a)*(fleft+fright)/2 + (b-(a+c)/2)*f2) / k
    assert max(abs(alt - scores[0])) < 5e-10
    assert abs(max(np.minimum(*scores)) - stock['L']) < 5e-10


def check_scoring():
    tally = 0
    for n in range(4, 10):
        for word in itertools.product([False, True], repeat=n):
            bits = np.array(word)
            for k in range(1, (n-2)//2+1):
                brute(bits, k)
                tally += 1
    rng = np.random.default_rng(109)
    for n in (202, 203, 509, 4097):
        for bits in (rng.integers(2, size=n, dtype=np.int8).astype(bool),
                     (np.arange(n) % 100 < 50)):
            for k in range(1, 101):
                brute(bits, k)
                tally += 1
    print('literal phase loops, T pair decomposition, scores, grids', tally, 'checks')
    print('cut', protocol['CUT'])


def rate(h):
    # Per original frame in the long-record limit. k=1.
    return h @ logs.T / np.array([[1.], [2.]])


def exposures(c, corr, times, detector):
    def transition(a, b, dt):
        p = (c, 1-c)[b]
        return p + ((a == b) - p) * corr ** dt
    hist = np.zeros((2, 3))
    p0 = f1 = f2 = 0.
    for x in itertools.product([0, 1], repeat=len(times)):
        p = (c, 1-c)[x[0]]
        for j, (t0, t1) in enumerate(zip(times, times[1:])):
            p *= transition(x[j], x[j+1], t1-t0)
        y = detector(x)
        labels = [int(a != b) for a, b in zip(y, y[1:])]
        p0 += p * (y[0] == 0)
        f1 += p * (y[0] != y[1])
        f2 += p * (y[0] != y[2])
        for g in (0, 1):
            hist[g, labels[0] + labels[1+g]] += p
    assert np.allclose(hist.sum(axis=1), 1)
    print('p0, flip1, flip2', np.round([p0, f1, f2], 12))
    print('rho1, rho2', 1 - np.array([f1, f2]) / (2*p0*(1-p0)))
    print('hist T/B', hist)
    print('rates T/B', rate(hist))
    return hist


def check_exposures():
    print('symmetric, nonoverlapping, two endpoint pulses')
    times = [u + v for u in range(4) for v in (0., .99)]
    h = exposures(.7, .05, times, lambda x: [max(x[j:j+2]) for j in range(0, 8, 2)])
    assert rate(h)[0, 0] > 0 and rate(h)[1, 0] < 0
    print('symmetric, overlapping, three-point max')
    h = exposures(.8, .01, list(range(6)), lambda x: [max(x[j:j+3]) for j in range(4)])
    a = .802
    z = .8 * a**2
    assert np.allclose(h[:, 2], [z*(1-a)**2, z*a*(1-a)**2])
    assert min(rate(h)[:, 0]) > 0
    print('genuine three-frame example, common and center-specific log growth')
    print(np.array([[.64, .32, .04], [.61, .38, .01]]) @ logs.T)


def expectation(ps, w):
    p = np.array([1 - ps[0], ps[0]])
    for f in ps[1:]:
        p = (p @ w) * [1-f, f]
    return p.sum()


def check_clock():
    # Equilibrium continuous-time two-state chain with independent flip increments.
    for pattern in ((1, -1), (1, 1, -1, -1)):
        dt = [1 + .0018 * pattern[j % len(pattern)] for j in range(201)]
        ps = [(1 - (1 - 2*q)**t)/2 for t in dt]
        stamps = np.cumsum([0.] + [.005*t for t in dt])
        csv = 'time,posterior_x,base_x\n' + ''.join(f'{t:.10f},1,0\n' for t in stamps)
        assert len(protocol['decode'](csv.encode())[0]) == 202
        if len(pattern) == 2:
            v = expectation(ps, W[0])
            assert v > 1
            print('jitter T expectation', v)
        else:
            v = [expectation(ps[j::2], W[0]) for j in (0, 1)]
            assert min(v) > 1
            print('jitter B individual expectations', v)
            full = math.prod(expectation(ps[j::2], np.sqrt(W[0])) for j in (0, 1))
            print('jitter B geometric mean expectation', full)
    print('jitter penalty times (N-k)/(k+g)')
    for k in [0, 2, 3, 10, 100]:
        a = .002 if not k else .002*k/(k-1-.002)
        eps = -math.log1p(-a) / math.e
        print('T' if not k else f'B k={k}', math.log1p(4*eps))


if __name__ == '__main__':
    np.set_printoptions(precision=12)
    check_scoring()
    check_exposures()
    check_clock()
    print('All checks passed. No experimental files read.')
