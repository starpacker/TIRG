"""Exact Gaussian constants for the 03R.15 mixed inequality. Standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod

r, b, lam = map(F, ("2.974", ".824", ".00165"))
omega = (9, 18, 45)
rho = sum(omega) + 3*r
lattice = {p: 9*sum(i*i for i in p) for p in product(range(-3, 4), repeat=3)
           if sum(i*i for i in p) <= 9}
assert len(lattice) == 123


def diff(i, j):
    return tuple(x-y for x, y in zip(i, j))


@lru_cache(None)
def q(k):
    return r+k


V = sum(1/q(k) for k in lattice.values())
e1 = r-1-(b*b+V)/2
c0 = sum(q(k)*(F(sum(omega)-2*k, 50)-b) for k in omega)/(rho*prod(map(q, omega)))


def a(*shells):
    return kernel(tuple(sorted(shells)))


@lru_cache(None)
def kernel(shells):
    # Symmetric on all legs, including both matrix indices.
    n = len(shells)-1
    if n == 1:
        assert shells[0] == shells[1]
        return -e1/(2*(q(shells[0])+1+F(2, 5)*shells[0]))
    if n == 2:
        force = [F(sum(shells)-2*k, 100)-b/2 for k in shells]
    else:
        assert n == 3
        force = [-F(1, 6)]*4
    num = sum(q(k)*f for k, f in zip(shells, force))
    den = sum(q(k)*(1+F(2, 5)*k) for k in shells)
    den += sum(map(q, shells))**2-sum(q(k)**2 for k in shells)
    return -n*num/(2*den)


def trace():
    # Pair difference = i-j = p-(-s). Store multiplicities by shell.
    pairs = defaultdict(Counter)
    for i, I in lattice.items():
        for j, J in lattice.items():
            pairs[diff(i,j)][I,J] += 1
    linear, quad = Counter(), Counter()
    for d, hist in pairs.items():
        for (I,J), m in hist.items():
            if d in lattice:
                linear[I,J,lattice[d]] += m
            for (P,S), n in hist.items():
                quad[I,J,P,S] += m*n
    print("ordered counts", sum(linear.values()), sum(quad.values()))
    t0 = sum(a(I,I)**2 for I in lattice.values())
    t1 = sum(m*a(I,J,P)**2/q(P) for (I,J,P), m in linear.items())
    t2 = sum(2*m*a(I,J,P,S)**2/(q(P)*q(S)) for (I,J,P,S), m in quad.items())
    return t0,t1,t2


def cross():
    # Enumerate all permitted ordered G matrix entries, both orientations.
    hist, lj, li = Counter(), Counter(), Counter()
    for i,I in lattice.items():
        for j,J in lattice.items():
            p = diff(i, j)
            if p not in lattice:
                continue
            P = lattice[p]
            if tuple(sorted((I,J,P))) != omega:
                continue
            hist[I,J,P] += 1
            for h,H in lattice.items():
                if diff(j,h) in lattice:
                    lj[I,J,P,H,lattice[diff(j,h)]] += 1
                if diff(h,i) in lattice:
                    li[J,I,P,H,lattice[diff(h,i)]] += 1
    assert len(hist) == 6 and set(hist.values()) == {24}
    assert lj == li
    x01 = sum(m*(a(I,I)+a(J,J))*a(I,J,P)/q(P) for (I,J,P),m in hist.items())
    x12 = sum(4*m*a(J,H,D)*a(H,I,D,P)/(q(D)*q(P))
              for (I,J,P,H,D),m in lj.items())
    return x01/(24*rho),x12/(24*rho)


def bracket(name, x, digits=16):
    scale = 10**digits
    low = x*scale//1
    assert F(low, scale) <= x < F(low+1, scale)
    print(name, "[",low,",",low+1,") /",scale)


def constants():
    return sum(trace()),sum(cross())


def run():
    terms = trace()+cross()
    t = sum(terms[:3])
    x = sum(terms[3:])
    limit = (x-c0)/lam-t
    for name,y in zip(("N0","N1","N2","G01","G12"),terms):
        bracket(name,y)
    for name,y in [("Etr",t),("EG",x),("C0",c0),("base",c0+lam*t-x),
                   ("J critical",limit)]:
        bracket(name,y)
    assert F(".012") < t < F(".013")
    assert F(".0000004") < x < F(".0000007")
    assert limit > F(".022")
    return limit


def point_check():
    """Optional diagnostic against the sparse matrices of 03R.15."""
    from pathlib import Path
    import sys
    import numpy as np
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"goal03r15"))
    import mixed as m
    z = m.pack(np.cos(np.arange(123)))/np.sqrt(m.q)
    N,_ = m.noise(1+.4*m.k)(z+m.mean)
    ids = {i:j for j,i in enumerate(lattice)}
    assert list(ids) == list(map(tuple,m.u))
    M = np.zeros_like(N)
    G = np.zeros_like(N)
    pairs = defaultdict(list)
    for p in lattice:
        for ms in lattice:
            s = tuple(-x for x in ms)
            pairs[diff(p,ms)].append((p,s))
    for i,I in lattice.items():
        for j,J in lattice.items():
            d = diff(i,j)
            coef = float(a(I,J)) if i == j else 0
            if d in lattice:
                coef += float(a(I,J,lattice[d]))*z[ids[d]]
                if tuple(sorted((I,J,lattice[d]))) == omega:
                    G[ids[i],ids[j]] = z[ids[d]]/(24*float(rho))
            for p,s in pairs[d]:
                wick = z[ids[p]]*z[ids[s]]-(1/m.q[ids[p]] if i == j else 0)
                coef += float(a(I,J,lattice[p],lattice[s]))*wick
            M[ids[i],ids[j]] = coef
    dN = np.max(np.abs(N-M))
    dG = np.max(np.abs(G-m.cubic(m.L[3])[1](z)/float(rho)))
    print("numerical point differences", dN, dG)
    assert dN < 1e-14 and dG < 1e-15


if __name__ == "__main__":
    import sys
    run()
    if "--point" in sys.argv:
        point_check()
