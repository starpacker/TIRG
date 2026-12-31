"""Check cubic group, charge closure and the delayed witnesses by exact algebra."""
from fractions import Fraction as F
from itertools import permutations, product

K = {"p": (1, 0, 0), "q": (-1, -1, 0), "a": (1, 2, 0), "b": (2, 1, 0)}
HARMONICS = {"p": (1, 0), "q": (0, 1), "a": (-1, -2), "b": (1, -1)}
R = F(1, 8)
GROUP = tuple(product(permutations(range(3)), product((-1, 1), repeat=3)))
WITNESSES = {
    "a": (("p", 1), ("q", 1), ("q", 1), ("a", 1)),
    "b": (("p", 1), ("q", -1), ("b", -1)),
}


def transform(o, v):
    order, signs = o
    return tuple(sign * v[j] for sign, j in zip(signs, order))


def signed(s, v):
    return tuple(s * x for x in v)


def total(vs):
    return tuple(map(sum, zip(*vs)))


def overlap(o):
    matches = {}
    for label, target in K.items():
        for source, k in K.items():
            for sign in (-1, 1):
                if signed(sign, transform(o, k)) == target:
                    assert label not in matches
                    matches[label] = source, sign
    return matches


def delayed(maps, cam, lag):
    # Strip off mode normalizations and the extra t in the lag-one test.
    value = F(0)
    for d in maps:
        if not all(k in d for k, _ in WITNESSES[cam]):
            continue
        charges = [signed(s * d[k][1], HARMONICS[d[k][0]]) for k, s in WITNESSES[cam]]
        assert total(charges) == (0, 0)
        source = d[cam][0]
        kernel = {0: F(1), 1: R, 2: R}
        factor = kernel[abs(charges[-1][0])] * kernel[abs(charges[-1][1])]
        amp = {1: F(1), 5: F(source == "a", 2)}[lag]
        value += amp * (factor / 2) ** lag
    return value


def main():
    assert len(GROUP) == 48
    maps = [overlap(o) for o in GROUP]
    counts = {k: sum(k in d for d in maps) for k in K}
    assert counts == dict(p=16, q=8, a=8, b=8)
    for cam, terms in WITNESSES.items():
        charges = [signed(s, K[k]) for k, s in terms]
        assert total(charges) == (0, 0, 0)
        for mask in range(1, 2**len(charges) - 1):
            assert total([k for i, k in enumerate(charges) if mask & (1 << i)]) != (0, 0, 0)
        full = [d for d in maps if all(x in d for x in ("p", "q", cam))]
        assert len(full) == 4
        assert all(d[cam][0] == cam and d["p"][1] == d["q"][1] == d[cam][1] for d in full)
    alias = [d for d in maps if d.get("b", (None,))[0] == "a"]
    assert len(alias) == 4
    assert all("p" not in d or "q" not in d for d in alias)
    assert all(K[k][0] % 2 for k in ("p", "q", "a"))
    assert delayed(maps, "a", 1) == delayed(maps, "b", 1) == 2 * R**2
    assert delayed(maps, "a", 5) == R**10 / 16
    assert delayed(maps, "b", 5) == 0
    print("signed axis permutations:", len(GROUP))
    print("independent contributions:", counts)
    print("no proper neutral subsets, four full seeds for each camera")
    print("rotated A delays in B never include both parent modes:", len(alias))
    print("unnormalized lag-one coefficient of t (A and B):", delayed(maps, "a", 1))
    print("unnormalized lag-five coefficients:", delayed(maps, "a", 5), delayed(maps, "b", 5))


if __name__ == "__main__":
    main()
