"""Deterministic accounting checks only. No physical simulation."""
from fractions import Fraction as F

p, d, j, m = 40, 20, 2, 2000
loss = 500
largest = 4*p + 2*j + 2 + 2
assert largest == 168 and 2*largest < loss
assert p > 26 > d+3
assert 2*p + j - 2*(p+6) == -10
assert 1 - F(d, 10) <= -1
assert 1 + loss + 2 + (F(3,10)-8)*m < 0
base = 6 + 2*loss
assert base == 1006
assert -base + (2-F(6,10))*m == 1794 > 1
assert base + F(6,10)*m == 2206
assert 8-30 < -18
assert F(3, 4) / F(1, 2) == F(3, 2)
assert F(1,3) + F(2,3) / 4 == F(1,2)
print('OK: 168 derivatives, margin 1794, logarithmic power 2206.')
