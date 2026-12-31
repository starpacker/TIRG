"""Deterministic algebra only for RESPONSE_WARD_ZH.md, no physical integration."""
from fractions import Fraction as Q
from itertools import product


def check(ok, name):
    if not ok:
        raise AssertionError(name)


# The first Ward law has beta-zeta, the second beta+zeta.
for beta, zeta, field, n in product((Q(0), Q('0.15625'), Q('.234')),
                                     (Q(0), Q('.15'), Q(1)),
                                     (Q(-7), Q(0), Q(5)), (Q(4), Q('4.38'))):
    quadratic = 6 + 6*(beta-zeta)*field
    before = 2*n*field + (beta+zeta)*quadratic
    after = (2*n+6*(beta**2-zeta**2))*field + 6*(beta+zeta)
    check(before == after, "discounted Ward signs")

# Packet radius includes axis rounding error for R >= 1000.
radius = Q('1.733') * Q('.005') + Q(1, 2000)
check(Q('1.733')**2 > 3 and 2*radius < Q('.03'), "plateaux")
p = ((Q('.18'), Q(0)), (Q(0), Q('.35')))
centres = [(s*x, s*y) for x, y in p for s in (1, -1)]
bands = [((2*p[0][0], Q(0)), (-2*p[0][0], Q(0))),
         ((Q(0), 2*p[1][1]), (Q(0), -2*p[1][1])), tuple(centres[:2])]


def distance_squared(x, y):
    return sum((a-b)**2 for a, b in zip(x, y))


for i, band in enumerate(bands):
    for x in centres:
        check((i == 2 and x in band) or all(
              distance_squared(x, b) > (radius+Q('.05'))**2 for b in band),
              "linear leakage")
    if i == 2:
        continue
    for x, y in product(centres, repeat=2):
        z = (x[0]+y[0], x[1]+y[1])
        check((x == y and z in band) or all(
              distance_squared(z, b) > (2*radius + Q('.05'))**2 for b in band),
              "quadratic leakage")
check((Q('.35')-Q('.0005'))**2-(Q('.18')+Q('.0005'))**2 > Q('.089'),
      "different input frequencies")
check(2*Q('.005')-Q(1,1000) >= Q('.009'), "positive packet density")

# The real low-frequency test vector of GRADIENT_UPPER_ZH.md.
r = Q(1,2)-Q(1,60)
check(Q(2,3)**3*r**3/6 > Q('.005'), "one-direction quadratic coefficient")
check(Q('4.38')*(9*Q('.62')+2)/r**3 < 300, "mean Fisher")
check(2*Q('1e-6')*300/Q('.005') < Q('.4')**2, "quadratic small ball")
print("PASS: discounted Ward signs, 3 interior bands, quintic determinant geometry, "
      "gradient probe constants.")
