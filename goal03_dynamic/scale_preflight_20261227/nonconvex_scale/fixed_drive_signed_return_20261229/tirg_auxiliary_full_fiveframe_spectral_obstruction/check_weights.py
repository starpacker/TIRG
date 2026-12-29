"""Exact barycentric spectral fixture; abstract mathematical obstruction, not M1."""
from fractions import Fraction
from itertools import combinations
z = [Fraction(1, 2**i) for i in range(1, 7)]
u = []
for i, x in enumerate(z):
    product = Fraction(1)
    for j, y in enumerate(z):
        if i != j:
            product *= x-y
    u.append(1/product)
moments = [sum(w*x**k for w,x in zip(u,z)) for k in range(6)]
assert moments[:5] == [0]*5
assert moments[5] == 1
# proportional to the short-lag observed T coefficient;
# common factor delta*exp(mu*h)/sqrt(6) is positive.
slope = sum(w*Fraction(i)/(1-x) for i,(w,x) in enumerate(zip(u,z),1))
assert slope != 0
print("zero reachable-space moments:", moments[:5])
print("first uncanceled monomial:", moments[5])
print("exact nonzero local T factor:", slope)
