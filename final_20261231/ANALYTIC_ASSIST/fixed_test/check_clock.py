"""Exact algebraic spot checks. No paths, parameter fitting or quadrature."""
from fractions import Fraction as F
from itertools import product


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


# Bochner cross after x = T v. This factor is also needed in the scalar potential.
for k, s, v in product((F(0), F(3,7), F(1)),
                       (F('.0648'), F('.1'), F('.15')), (F(-3), F(2))):
    g = 1 - s*k
    t = (1 + g)/2
    ell = k*g/t
    check(t*(k*g/t)*v == ell*(t*v) == k*g*v, 'weighted cross in true gradient')

# The one-dimensional weighted Poincare identity coefficient uses the two sides
# of the cut once. No extra factor two survives.
for upper, left, right in product((F(1,8), F(1,2), F(3,4)),
                                  (F(-5), F(0)), (F(1), F(7))):
    lower = 1 - upper
    mean = upper*right + lower*left
    mass = upper*(right-mean)
    check(mass == lower*(mean-left) == upper*lower*(right-left),
          'threshold loading')

# Set B = r times a conditional separation, A = s^2 times true clock.
# Choose p=A/W^2 so all scale comparisons use only rational operations.
for B, A, variance, W in product((F(1,8), F(1)), (F(1,7), F(5)),
                                 (F(1,3), F(1)), (F(8), F(1000000))):
    p = A/W**2
    K = B/(p*W)
    k = B/p
    clock = A/variance
    check(k == W*K == A*K**2/B, 'scale splitting')
    check(p*W == A/W == B/K, 'one interval loading and energy balance')
    check((B/K)**2 == p*A, 'threshold anti-concentration')
    check(variance*k*clock/W**2 == A*k/W**2 == B, 'joint path time scale')
    check(p/K/(B/K) == 1/k, 'joint Dirichlet ratio')
    check(K**2 == B**2/(p*variance*clock), 'multiplicity contribution')
    lam = 5*p/B
    check(B/lam-p/lam**2 == F(4,5)*B/lam, 'discounted threshold')
    check(lam*(B/lam)**2 == B**3/(5*p), 'discounted energy scale')
print("PASS: metric factor, two-sided Stein cut, discounted energy, "
      "anti-concentration and slow-subspace scales.")
