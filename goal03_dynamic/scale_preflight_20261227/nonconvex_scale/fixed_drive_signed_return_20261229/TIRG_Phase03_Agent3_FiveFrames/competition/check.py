"""D-B04. Exact-rational certification of the two original conjugate lines jointly.
No input data or stochastic simulation. Values printed are truncated downwards.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import cmp_to_key, lru_cache
from itertools import permutations, product
from math import gcd, isqrt

UNIT = 10**24
N = 32


@lru_cache(None)
def root(r):
    """Lower and upper bounds for a nonnegative rational square root."""
    r = F(r)
    n = isqrt(r.numerator * UNIT**2 // r.denominator)
    return F(n, UNIT), F(n + 1, UNIT)


def caps(tau):
    n = F('4.19')
    c = F(1,18)-F('.0972')*15/108
    dz = F(1,18)-F('.0972')/144
    z = F(int(1000*(root(tau**2 + 4*n*dz)[1]-tau)/(2*dz))+1, 1000)
    q = F(int(100*z*(root(tau**2 + 12*n*c)[1]-tau)/(2*c))+2, 100)
    t = (q-F('.01'))/z
    assert n - tau*z - dz*z*z < 0 and 2*dz*z + tau > 0
    assert c*t*t+tau*t > 3*n and 2*c*t+tau > 0
    return tau, z, q


@lru_cache(None)
def weight(tau, z, q, rho, var):
    a = 9 + tau
    c = q/36 + F('.3888')*z
    assert q > z*z
    m = min(z*rho, root(q*(1+var))[1])
    if z*z*(1+var) <= q:
        m = min(m, z+root(var*(q-z*z))[1])
    beta = m/(12*a)
    d = 1+rho*c/a**2
    return 1 / ((root(d)[1]+root(d+4*beta)[1])/2+beta)


def cross(v, w):
    return v[0]*w[1] - v[1]*w[0]


def sub(v, w):
    return v[0]-w[0], v[1]-w[1]


def norm2(v):
    return v[0]**2 + v[1]**2


def half(v):
    return int(v[1] < 0 or (v[1] == 0 and v[0] < 0))


def compare(v, w):
    if half(v) != half(w):
        return half(v)-half(w)
    return -cross(v, w)


@lru_cache(None)
def angular(j, k):
    # Rows are q+, -q-, -q+, q-.
    shifts = []
    for s, t in [(1, 1), (-1, 1), (-1, -1), (1, -1)]:
        a = tuple(s*x for x in j)
        b = tuple(t*x for x in k)
        r = tuple(x+y for x, y in zip(a, b))
        shifts.append((a, b, r))
    assert len({r for _, _, r in shifts}) == 4
    pts = {p for row in shifts for p in row}
    rays = set()
    for p, w in permutations(pts, 2):
        x, y = sub(p, w)
        d = gcd(x, y)
        rays.add((-y//d, x//d))
    rays = sorted(rays, key=cmp_to_key(compare))
    area = defaultdict(lambda: [F(0), F(0)])
    for u, v in zip(rays, rays[1:] + rays[:1]):
        assert cross(u, v) > 0
        def key(p):
            return sum((x+y)*z for x, y, z in zip(u, v, p))
        order = sorted(pts, key=key)
        seen = set()
        for a, b in zip(order, order[1:]):
            assert key(a) < key(b)
            seen.add(a)
            d = tuple(int(s in seen)-int(t in seen) if r in seen else 2
                      for s, t, r in shifts)
            if -1 not in d and 1 not in d:
                continue
            packet = [r for _, _, r in shifts if r in seen]
            diffs = {sub(x, y) for x, y in permutations(packet, 2)}
            assert len(diffs) == len(packet)*(len(packet)-1)
            diff = sub(b, a)
            # Integral over polar angle exactly gives pi/2.
            vals = [(cross(diff, v)/V - cross(diff, u)/U)/2
                    for V, U in product(root(norm2(v)), root(norm2(u)))]
            assert min(vals) > 0
            area[d][0] += min(vals)
            area[d][1] += max(vals)
    for i in range(4):
        terms = [[d[i]*a for a in bounds] for d, bounds in area.items() if d[i] != 2]
        jlo, jhi = root(norm2(j))
        klo, khi = root(norm2(k))
        assert sum(map(min, terms)) <= jhi-klo
        assert sum(map(max, terms)) >= jlo-khi
    return area


@lru_cache(None)
def eig(d, x, y):
    vals = [(t, b*b) for t, b in zip(d, (x, y, x, y)) if t != 2]
    n = sum(v for t, v in vals)
    s = sum(v*t*t for t, v in vals)
    h = sum(v*t for t, v in vals)
    if not n*s or (h < 0 and h*h == n*s):
        return F(0), F(0), F(-h), F(1), F(0)
    lo, hi = root(n*s)
    assert lo + h > 0
    # v = (D+sqrt(s/n))x. Each entry uses the original positive amplitude.
    r0, r1 = root(s/n)
    one = sum(b*max(abs(t+r0), abs(t+r1))
              for t, b in zip(d, (x, y, x, y)) if t != 2)
    euclid = 2*s + 2*min(h*r0, h*r1)
    assert euclid > 0
    rho = min(F(len(vals)), one**2/euclid)
    fourth = sum(v*v * max(F(0), t+r0, -t-r1)**4 for t, v in vals)
    denom = 2*s + 2*max(h*r0, h*r1)
    var = 1-fourth/denom**2
    assert 0 <= var <= 1
    return (lo+h)/2, (hi+h)/2, (hi-h)/2, rho, var


def joint(params, j, k, plus_scale=F(1)):
    area = angular(j, k)
    lower = []
    costs = []
    upper = F(0)
    for switch in (0, 1):
        for t in range(N+1):
            x, y = F(1), F(t, N)
            if switch:
                x, y = y, x
            inc = out = pos = cost = F(0)
            for d, (l, u) in area.items():
                e = (plus_scale*d[0] if d[0] != 2 else 2, d[1],
                     plus_scale*d[2] if d[2] != 2 else 2, d[3])
                plus, p_up, minus, rho, var = eig(e, x, y)
                inc += l * plus * weight(*params, rho, var)
                out += u * minus
                pos += u * p_up
                n = F(4-d.count(2))
                cost += u*minus*(1-weight(*params, n, 1-1/n))
            costs.append(cost/(2*(x*x+y*y)))
            lower.append((inc-out)/(2*(x*x+y*y)))
            if t == 0:
                upper = max(upper, pos/2)
    result = min(lower)-(upper+max(0,-min(lower)))/(4*N*N)
    if params[0] == -1 and k == a and j in (ca, cb):
        h = F(1, 4*N*N)
        beta = (1+h)*max(costs) + h*upper
        cap, budget, gamma = {
            (ca, 1): (468758, 29300, 263908),
            (cb, 1): (579047, 21300, 243646),
            (ca, F(31,43)): (459763, 19900, 211459),
            (cb, F(25,49)): (578698, 6200, 126168),
        }[j, plus_scale]
        assert beta < F(cap, 10**6)
        assert gamma > budget and (gamma-budget)**2 > 4*budget*cap
        print('negative cost upper', j, plus_scale, cap, 'sufficient budget', budget)
    return result


def show(x):
    return f'{x*10**6//1:06d}'


a, b, ca, cb = (1, 0), (1, 1), (1, 2), (2, 1)
routes = ((ca, a), (cb, a), (ca, b), (cb, b), (b, a))
for t in ('-1', '-.716', '-.45', '-.397', '-.1', '0'):
    params = caps(F(t))
    bounds = [joint(params, j, k) for j, k in routes]
    assert bounds[2] == bounds[3]
    print(t, *params[1:], 'micro-units', *map(show, bounds))
    expected = {
        '-1': (263908, 243646, -142882, -142882, -185328),
        '-.716': (398465, 386414, 437, 437, -99037),
        '-.45': (529137, 523552, 136976, 136976, -16144),
        '-.397': (555092, 550661, 163832, 163832, 239),
        '-.1': (694985, 695487, 306460, 306460, 87725),
        '0': (738427, 740071, 350045, 350045, 114675),
    }[t]
    assert all(v >= F(ref, 10**6) for v, ref in zip(bounds, expected))
    if t == '-1':
        gain = weight(*params, F(1), F(0))
        print('collinear micro-units', show(root(2)[0]*gain))
        assert root(2)[0]*gain > F('.887783')
        for j, ratio in ((ca, F(31,43)), (cb, F(25,49))):
            val = joint(params, j, a, ratio)
            print('Hodge', j, ratio, show(val))
            assert val > (F('.211459') if j == ca else F('.126168'))

for t, j, k in [('-.717', ca, b), ('-.398', b, a)]:
    val = joint(caps(F(t)), j, k)
    print('price below zero at', t, show(val))
    assert val < 0


def mask(x, j, r):
    return norm2(sub(x, j)) <= r*r


def multiplier(x, j, m):
    t = 18*sum(s*v for s, v in zip(x, j))
    k = 18*norm2(x)
    return F(-k+2*t, k + 3*m - t + 18*norm2(j))


def row(x, j, k, m, r):
    return mask(x, j, r)*multiplier(x, j, m) - mask(x, k, r)*multiplier(x, k, m)


# This tests only the geometry obstruction. Neither m nor a trajectory is sampled.
u, v = 1, 0
for _ in range(6):
    u, v = 9*u+20*v, 4*u+9*v
    r, n = 3*u, 3*v
    assert r*r - 5*n*n == 9
    for j, x in [(ca, (2*n, -n)), (cb, (n, -2*n))]:
        y = tuple(-s for s in x)
        assert mask(x, j, r) and mask(y, j, r)
        assert mask(x, a, r) and not mask(y, a, r)
        assert row(x, j, a, 1, r) + row(y, j, a, 1, r) < 0
print('six Pell pairs passed for each camera')
