"""Exact tensor-source coefficient replay. No physical time evolution."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict


def norm2(k):
    return sum(t*t for t in k)


def run(r):
    sphere = [k for k in product(range(-r, r+1), repeat=3) if norm2(k)<=r*r]
    data = defaultdict(list)
    for p, j in product(sphere, repeat=2):
        k = tuple(a+b for a,b in zip(p,j))
        if norm2(k)>r*r:
            continue
        # nonconstant real symmetric weights, common denominator suppressed
        weight = ((1+norm2(p))*(1+norm2(j)))**2
        dot = sum(a*b for a,b in zip(p,j))
        data[k].append((weight, dot))
    for test in (lambda p: norm2(p)%2==0,
                 lambda p: (p[0]+p[1]-p[2])%3==0,
                 lambda p: 2*norm2(p)<=r*r):
        data[len(data)] = [(1,-norm2(p)) for p in sphere if test(p)]
    for parts in data.values():
        mass = sum(w for w,t in parts)
        num = sum(w*t for w,t in parts)
        den = sum(w*(mass*t-num)**2 for w,t in parts)
        assert den > 0
        # t=p·j/r², d=σ² Σ W (t−m)². Factor out −2a from T.
        d = F(2*den, r**7*mass**2)
        zeroth = F(2*sum(w*(mass*t-num) for w,t in parts), r**5*mass)/d
        first = F(2*sum(w*t*(mass*t-num) for w,t in parts), r**7*mass)/d
        assert zeroth == 0 and first == 1
    print(f'R={r}: {len(data)} tensor selectors, cubic=0, active=1')


if __name__ == '__main__':
    for r in range(2, 6):
        run(r)
