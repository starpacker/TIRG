"""Six factors at the original five nodes. All comparisons use rational upper bounds."""
from hermite import necessary
from gram import (F, root, GR, gram, prefix, blocks, rest, rho, a, b, q,
                  modes, dot, add, defaultdict, ymoment, factorial)
from slope import s4, nu
from two import hermite_norm
from functools import lru_cache

rates = (F(95, 2), F(105, 2), -50, 100, 140, 155)
h = F(1, 250)
T = 4*h
chi = F('.09441')
V4 = 122
j1 = 55
j2 = s4*V4
Dd = root(root(rho)*sum(n*F(167, 2)*3**(n-1)*v*v for n, v in
                        zip((1, 3, 5), map(F, ['.011', '.289', '.053']))))
assert sum(F(11, 10)**i/factorial(i) for i in range(20)) > 3
assert root(F('1.10')) < F('1.05')
j14 = 66 + F('.377') + Dd + F('1.05')*27*F('1.284') + F('.454')
assert j14 < 134
# Frobenius norm of DV.
D = {k: sum(4*(dot(i, k)+21)**2/q[k] for i in modes if add(i, k) in modes)
     for k in modes}
assert all(D[k] == D[tuple(-x for x in k)] for k in D)
mean = sum(D.values())
var = 2*sum(x*x for x in D.values())
DV4 = root(mean**2+2*mean*root(chi*var)+rho*var, 4)
assert DV4 < 770


def moment(d):
    @lru_cache(None)
    def upper(p, r=1):
        assert p >= 2*r > 0
        x = root(rho**r, p)*root(sum(v*F(p-r, r)**n for n, v in d.items()))
        if p == 4*r:
            x = min(x, root(hermite_norm(d, 2)))
        return x
    return upper


def right(arm, w):
    # All words with >=3 jumps. Then at most two, added before taking norms.
    totals = [defaultdict(F) for d in (0, 1)]
    for t in range(2, len(w)):
        for (j, n), cap in blocks(arm, w[:t], False).items():
            for (i, k), x in rest(j, n, w[t:]).items():
                totals[0][i, k] += cap*x
                totals[1][i, k-1] += cap*x*root(F(167, 2)*k if k > 1 else F(95, 2))
    sq = [defaultdict(F) for d in (0, 1)]
    for (j, n, E), v in GR[arm].items():
        rate = F(5*n, 2)+9*E
        m = gram(prefix(rates[arm], rate, w, True), v)
        sq[0][j, n] += m
        sq[1][j, n-1] += m*rate
    for d in (0, 1):
        for k, x in sq[d].items():
            if x:
                totals[d][k] += root(x)
    return [moment({l: x*x for (j, l), x in t.items() if j == i and x > 0})
            for t in totals for i in (0, 1, 2)]


def left(arm, j):
    # arm=0 means G as left factor. The one-jump fourth moments are verified in left.cpp.
    w = (rates[arm], rates[2])
    p = blocks(arm, w, False)
    y = moment({n: x*x for (l, n), x in p.items() if l == j and x > 0})
    if j == 2:
        return y(2)
    m = [[F('25.1'), F('6.52')], [755, 246]][j][arm]
    v = [[F('33.5'), F('16.21')], [939, 506]][j][arm]
    return root(m*m+root(chi)*v*v)+y(2), root(rho, 4)*v+y(4)


def first(arm, Z):
    if arm:
        return root(Z(2)**2/24)
    return min(root(ymoment((b,b),p)**2/6+4*ymoment((a,b),p)**2/12)*Z(2*p,p-2)
               for p in range(4, 34, 2))


def second(Z):
    return min(root(ymoment((b,),p)**2/6+
                    (ymoment((a,),p)**2+ymoment((b,),p)**2)/12)*Z(2*p,p-2)
               for p in range(4, 34, 2))


def estimate(arm, w, horizon):
    M = V4*root(horizon/2)
    score = root(s4*s4+M*M)
    score2 = root(nu*nu+(s4*M+V4**2*horizon*root(F(3, 8)))**2)
    Z, B, C, dZ, dB, _ = w
    Y2, Y4 = left(1-arm, 0)
    I2, I4 = left(1-arm, 1)
    K2 = left(1-arm, 2)
    Om2, Om4 = ((20, 38), (64, 69))[arm]
    print('left L2 L4 by coefficient', *map(float, (Y2, Y4, I2, I4, K2)))
    print('right L2 L4 by coefficient then gradient',
          *[tuple(round(float(X(p)), 5) for p in (2, 4)) for X in (Z, B, C, dZ, dB)])
    regular = [score2*Y4*Z(4), score*(Y4*B(2)+I4*Z(2)), Y2*C(2)+I2*B(2)+K2*Z(2)]
    curl = 2*(Om4*(score+horizon*DV4)*dZ(2)+Om2*dB(2))
    linear = 2*abs(rates[1-arm]+rates[2])*((j2+j14*M)*first(arm, Z)+j1*first(arm, B))
    hessian = 0
    if arm == 0:
        hessian = 8*((j2+j14*(M+horizon*DV4))*second(dZ)+j1*second(dB))
    print('regular(2,1,0), curl, linear, Hessian, per 1e9',
          *[round(float(x/10**9), 6) for x in regular+[curl, linear, hessian]])
    return sum(regular)+curl+linear+hessian


def total(rates, horizon):
    return sum(estimate(arm, right(arm, (rates[arm], *rates[3:])), horizon)
               for arm in (0, 1))


if __name__ == '__main__':
    print('j1 L4, j2 L2, DV L4', *map(float, (j14, j2, DV4)))
    charge = total(rates, T)
    need = necessary(rates, h, h)
    print('pointwise bound', float(charge), 'required', float(need))
    assert charge < 463000000000 and need > 595490000000
    print('PASS at h=1/250')
