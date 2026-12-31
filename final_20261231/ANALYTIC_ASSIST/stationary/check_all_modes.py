"""Cosine polynomial identities behind the moving-angle calculation."""
from collections import defaultdict
from fractions import Fraction as F


def prod(c, d):
    result = defaultdict(F)
    for j, x in c.items():
        for k, y in d.items():
            result[j+k] += x*y*F(1, 2)
            result[abs(j-k)] += x*y*F(1, 2)
    return {k: v for k, v in result.items() if v}


lhs = prod({1: 2}, {1: 1})
rhs = prod({3: 2, 5: -2}, {1: 1})
assert lhs == {0: 1, 2: 1} and rhs == {2: 1, 6: -1}
for n in [2, 4]:
    assert prod(lhs, {n: 1}).get(0, 0) == prod(rhs, {n: 1}).get(0, 0)
print("PASS: angular discrepancy has support {0, 6}, orthogonal to modes 2 and 4")
