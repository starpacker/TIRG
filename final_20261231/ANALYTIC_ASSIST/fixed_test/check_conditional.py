"""Exact deterministic algebra for CONDITIONAL_OBSTRUCTION_ZH.md.
No model samples, mode integrals, physical quadratures or data-file reads.
Only Python's standard library is used. This is not a proof of the analytic estimates.
"""
from fractions import Fraction as Q
from itertools import product


def check(test, label):
    if not test:
        raise AssertionError(label)


# A symmetric matrix toy instance is enough for the componentwise product rule.
# The test checks D * exp(H/D) * L^*(h exp(-H/D)) via pointwise jets.
def residual(b, divb, grad, lap, D):
    return grad * (b + grad) - D * (divb + lap)


for b, divb, g, lap, q, lq in product(range(-2, 3), repeat=6):
    D, h, dh, d2h = Q(2, 3), Q(5, 3), Q(3, 7), Q(-1, 7)
    r = residual(b, divb, g, lap, D)
    shifted = residual(b, divb, g + q, lap + lq, D)
    check(shifted == r + (b + 2*g)*q + q*q - D*lq, "transport residual")
    p1 = dh - g*h/D
    p2 = d2h - 2*g*dh/D + (g*g/(D*D)-lap/D)*h
    check(D*(D*p2 - b*p1 - divb*h) == D*(D*d2h-(b+2*g)*dh)+r*h,
          "remainder equation")


# Chain rule and order propagation in (4)-(6). For orders above 5 all
# degree bounds are flat, so verifying through 20 also checks that regime.
for d, next_degree in ((5, 4), (4, 2), (2, 0)):
    for k in range(21):
        for ell in range(1, k+1):
            exponent = max(d-ell, 2) - min(k-ell, 2)
            check(exponent <= max(d-k, 2), "derivative exponent")
        worst_square = max(max(d-i-3, 0) + max(d-(k-i)-3, 0) for i in range(k+1))
        worst_lap = max(d-k-4, 0)
        check(max(worst_square, worst_lap) <= (max(next_degree-k, 2)
              if next_degree else 0), "degree descent")

# For real R >= 60, R/3-1 > R/4 and 2R/3+R/4 < R.
check((Q(1, 3)-Q(1, 4))*60 > 1, "low band separation")
check(2*Q(1, 3)+Q(1, 4) < 1, "low band retention")
for R in range(60, 501):
    j = R//3
    check(4*j > R and 8*j+R <= 4*R, "integer mode tube")
    for m in range(1, R//3 + 1):
        check(2*m+(m-1) < R, "point polynomial bandwidth")

# Point example, shifted origin. e has equal coefficients in the retained ball.
# Along the first axis the exact coefficients of 4 P(sin^2(x/R)e) are below.
# Origin value zero and edge nonzero rule out proportionality with e.
for R in (60, 61, 120):
    coeff = lambda k: int(abs(k) <= R)
    compressed = lambda k: coeff(k)*(2*coeff(k)-coeff(k-2)-coeff(k+2))
    check(compressed(0) == 0 and compressed(R) == 1, "point block rank")

# Four distinct points on one axis at phases 0, pi/2, pi, 3pi/2.
# z^4=1 there. Kernel interpolation uses powers 0,...,3.
for s, t in product(range(4), repeat=2):
    val = sum((1j)**((s-t)*j) for j in range(4))
    check(val == (4 if s == t else 0), "four-point interpolation")

print("PASS: Fokker-Planck residual, auxiliary generator, degree descent 5->4->2->0, "
      "Fourier retention and point examples.")
