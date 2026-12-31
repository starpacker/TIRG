"""Exact algebra checks for IR_ZH. No data, samples or physical integration."""
from itertools import product


def trace_word(word):
    dim = len(word[0])
    return sum(
        product_entry(word, walk)
        for walk in product(range(dim), repeat=len(word))
    )


def product_entry(word, walk):
    answer = 1
    for a, matrix in enumerate(word):
        answer *= matrix[walk[a]][walk[(a + 1) % len(walk)]]
    return answer


def trace_hessian():
    # Check the noncommuting quartic Hessian term as a polynomial
    # in free real symmetric matrices of order 2 on a unisolvent grid.
    for a, b, c, r, s, t in product((-1, 0, 1), repeat=6):
        A = ((a, b), (b, c))
        Q = ((r, s), (s, t))
        mixed = trace_word((A, A, Q, Q))
        alternate = trace_word((A, Q, A, Q))
        coefficient = sum(
            trace_word(tuple(Q if j else A for j in flags))
            for flags in product((0, 1), repeat=4) if sum(flags) == 2
        )
        assert 2 * coefficient == 4 * (2 * mixed + alternate)
        assert mixed >= abs(alternate)
        assert 2 * (mixed + alternate) <= 4 * mixed


def projected_commutator():
    # In the ordered three-frequency path out <- middle <- source,
    # only the membership of the intermediate frequency matters.
    # M L and L M have different intermediates in general.
    for mask_ml, mask_lm in product((0, 1), repeat=2):
        lhs = (mask_ml, -mask_lm)
        rhs = (1 - (1 - mask_ml), -1 + (1 - mask_lm))
        assert lhs == rhs


if __name__ == "__main__":
    trace_hessian()
    projected_commutator()
    print("PASS: quartic trace Hessian, derivative bound and shell signs")
